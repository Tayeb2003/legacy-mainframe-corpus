#define WRF_PORT
#define MODAL_AERO
! Updated to CESM1.0.3 (CAM5.1.01) by Balwinder.Singh@pnnl.gov

  module eddy_diff

  !---------------------------------------------------------------------
  !                                                                     
  ! The University of Washington Moist Turbulence Scheme to compute eddy
  ! coefficients associated with dry and moist turbulences in the whole 
  ! atmospheric layers.                                                 
  !                                                                     
  ! For detailed description of the code and its performances, see      
  !                                                                     
  ! 1.'A new moist turbulence parametrization in the Community Atmospher
  !    by Christopher S. Bretherton and Sungsu Park. J. Climate. 2009. 2
  ! 2.'The University of Washington shallow convection and moist turbule
  !    and their impact on climate simulations with the Community Atmosp
  !    by Sungsu Park and Christopher S. Bretherton. J. Climate. 2009. 2
  !                                                                     
  ! For questions on the scheme and code, send an email to              
  !     Sungsu Park      at sungsup@ucar.edu (tel: 303-497-1375)        
  !     Chris Bretherton at breth@washington.edu                        
  !                                                                     
  ! Developed by Chris Bretherton at the University of Washington, Seatt
  !              Sungsu Park      at the CGD/NCAR, Boulder, CO.         
  ! Last coded on May.2006, Dec.2009 by Sungsu Park.                    
  !                                                                     
  !---------------------------------------------------------------------

  use diffusion_solver, only : vdiff_selector
#ifndef WRF_PORT 
  use cam_history,      only : outfld, addfld, phys_decomp
  use cam_logfile,      only : iulog
  use ppgrid,           only : pver
#else
  use module_cam_support,   only: iulog, pver,outfld, addfld, phys_decom
#endif

  implicit none
  private
  save

  public init_eddy_diff
  public compute_eddy_diff

  type(vdiff_selector)        :: fieldlist_wet                  ! Logica
  type(vdiff_selector)        :: fieldlist_dry                  ! Logica
  integer,          parameter :: r8 = selected_real_kind(12)    ! 8 byte

  ! --------------------------------- !
  ! PBL Parameters used in the UW PBL !
  ! --------------------------------- !

  character,        parameter :: sftype         = 'l'           ! Method

  character(len=4), parameter :: choice_evhc    = 'maxi'        ! 'orig'
  character(len=6), parameter :: choice_radf    = 'maxi'        ! 'orig'
  character(len=6), parameter :: choice_SRCL    = 'nonamb'      ! 'origi
 
  character(len=6), parameter :: choice_tunl    = 'rampcl'      ! 'origi
  real(r8),         parameter :: ctunl          =  2._r8        !  Maxim
  character(len=6), parameter :: choice_leng    = 'origin'      ! 'origi
  real(r8),         parameter :: cleng          =  3._r8        !  Order
  character(len=6), parameter :: choice_tkes    = 'ibprod'      ! 'ibpro

  ! Parameters for 'sedimenttaion-entrainment feedback' for liquid strat
  ! If .false.,  no sedimentation entrainment feedback ( i.e., use defau

  logical,          parameter :: id_sedfact     = .false.
  real(r8),         parameter :: ased           =  9._r8        !  Valid

  ! --------------------------------------------------------------------
  ! Parameters governing entrainment efficiency A = a1l(i)*evhc, evhc = 
  ! Here, 'ql' is cloud-top LWC and 'jt2slv' is the jump in 'slv' across
  ! the cloud-top entrainment zone ( across two grid layers to consider 
  ! --------------------------------------------------------------------

  real(r8),         parameter :: a1l            =   0.10_r8     ! Dry en
                                                                ! a1l = 

  real(r8),         parameter :: a1i            =   0.2_r8      ! Dry en
  real(r8),         parameter :: ccrit          =   0.5_r8      ! Minimu
  real(r8),         parameter :: wstar3factcrit =   0.5_r8      ! 1/wsta

  real(r8),         parameter :: a2l            =   30._r8      ! Moist 
  real(r8),         parameter :: a3l            =   0.8_r8      ! Approx

  real(r8),         parameter :: jbumin         =   .001_r8     ! Minimu
  real(r8),         parameter :: evhcmax        =   10._r8      ! Upper 

  real(r8),         parameter :: ustar_min      =   0.01_r8     ! Minimu
  real(r8),         parameter :: onet           =   1._r8/3._r8 ! 1/3 po
#ifndef WRF_PORT
  !pver is not a parameter in cam_support module in WRF, therefore ncvma
  integer,          parameter :: ncvmax         =   pver        ! Max nu
#else
  integer                     :: ncvmax  
#endif
  real(r8),         parameter :: qmin           =   1.e-5_r8    ! Minimu
  real(r8),         parameter :: ntzero         =   1.e-12_r8   ! Not ze
  real(r8),         parameter :: b1             =   5.8_r8      ! TKE di
  real(r8)                    :: b123                           ! b1**(2
  real(r8),         parameter :: tunl           =   0.085_r8    ! Asympt
  real(r8),         parameter :: alph1          =   0.5562_r8   ! alph1~
  real(r8),         parameter :: alph2          =  -4.3640_r8   !       
  real(r8),         parameter :: alph3          = -34.6764_r8   !       
  real(r8),         parameter :: alph4          =  -6.1272_r8   !
  real(r8),         parameter :: alph5          =   0.6986_r8   !
  real(r8),         parameter :: ricrit         =   0.19_r8     ! Critic
  real(r8),         parameter :: ae             =   1._r8       ! TKE tr
  real(r8),         parameter :: rinc           =  -0.04_r8     ! Minimu
  real(r8),         parameter :: wpertmin       =   1.e-6_r8    ! Minimu
  real(r8),         parameter :: wfac           =   1._r8       ! Ratio 
  real(r8),         parameter :: tfac           =   1._r8       ! Ratio 
  real(r8),         parameter :: fak            =   8.5_r8      ! Consta
  real(r8),         parameter :: rcapmin        =   0.1_r8      ! Minimu
  real(r8),         parameter :: rcapmax        =   2.0_r8      ! Maximu
  real(r8),         parameter :: tkemax         =  20._r8       ! TKE is
  real(r8),         parameter :: lambda         =   0.5_r8      ! Under-

  logical,          parameter :: use_kvf        =  .false.      ! .true.
  logical,          parameter :: use_dw_surf    =  .true.       ! Used i
                                                                ! If 'tr
                                                                !       
                                                                !       
                                                                ! If 'fa
                                                                !       
                                                                !       
                                                                !       

  logical,          parameter :: set_qrlzero    =  .false.      ! .true.

  ! ------------------------------------- !
  ! PBL Parameters not used in the UW PBL !
  ! ------------------------------------- !

  real(r8),         parameter :: pblmaxp        =  4.e4_r8      ! PBL ma
  real(r8),         parameter :: zkmin          =  0.01_r8      ! Minimu
  real(r8),         parameter :: betam          = 15.0_r8       ! Consta
  real(r8),         parameter :: betas          =  5.0_r8       ! Consta
  real(r8),         parameter :: betah          = 15.0_r8       ! Consta
  real(r8),         parameter :: fakn           =  7.2_r8       ! Consta
  real(r8),         parameter :: ricr           =  0.3_r8       ! Critic
  real(r8),         parameter :: sffrac         =  0.1_r8       ! Surfac
  real(r8),         parameter :: binm           =  betam*sffrac ! betam 
  real(r8),         parameter :: binh           =  betah*sffrac ! betah 

  ! ------------------------------------------------------- !
  ! PBL constants set using values from other parts of code !
  ! ------------------------------------------------------- !

  real(r8)                    :: cpair                          ! Specif
  real(r8)                    :: rair                           ! Gas co
  real(r8)                    :: zvir                           ! rh2o/r
  real(r8)                    :: latvap                         ! Latent
  real(r8)                    :: latice                         ! Latent
  real(r8)                    :: latsub                         ! Latent
  real(r8)                    :: g                              ! Gravit
  real(r8)                    :: vk                             ! Von Ka
  real(r8)                    :: ccon                           ! fak * 

  integer                     :: ntop_turb                      ! Top in
  integer                     :: nbot_turb                      ! Bottom

  real(r8), allocatable       :: ml2(:)                         ! Mixing

  CONTAINS

  !=====================================================================
  !                                                                     
  !=====================================================================
  
  subroutine init_eddy_diff( kind, pver, gravx, cpairx, rairx, zvirx, & 
                             latvapx, laticex, ntop_eddy, nbot_eddy, hyp
    !---------------------------------------------------------------- ! 
    ! Purpose:                                                        !
    ! Initialize time independent constants/variables of PBL package. !
    !---------------------------------------------------------------- !
    use diffusion_solver, only: init_vdiff, vdiff_select
#ifndef WRF_PORT 
    use cam_history,      only: outfld, addfld, phys_decomp
#else
    use module_cam_support,   only: outfld, addfld, phys_decomp  
#endif
    implicit none
    ! --------- !
    ! Arguments !
    ! --------- !
    integer,  intent(in) :: kind       ! Kind of reals being passed in
    integer,  intent(in) :: pver       ! Number of vertical layers
    integer,  intent(in) :: ntop_eddy  ! Top interface level to which ed
    integer,  intent(in) :: nbot_eddy  ! Bottom interface level to which
    real(r8), intent(in) :: gravx      ! Acceleration of gravity
    real(r8), intent(in) :: cpairx     ! Specific heat of dry air
    real(r8), intent(in) :: rairx      ! Gas constant for dry air
    real(r8), intent(in) :: zvirx      ! rh2o/rair - 1
    real(r8), intent(in) :: latvapx    ! Latent heat of vaporization
    real(r8), intent(in) :: laticex    ! Latent heat of fusion
    real(r8), intent(in) :: hypm(pver) ! Reference pressures at midpoint
    real(r8), intent(in) :: vkx        ! Von Karman's constant

    character(128)       :: errstring  ! Error status for init_vdiff
    integer              :: k          ! Vertical loop index
#ifdef WRF_PORT    
    !As pver is not parameter in the cam_support module in WRF, a value 
    ncvmax = pver        ! Max numbers of CLs (good to set to 'pver') 
#endif
    if( kind .ne. r8 ) then
        write(iulog,*) 'wrong KIND of reals passed to init_diffusvity --
#ifdef WRF_PORT
        call wrf_message(iulog)
#endif 
        stop 'init_eddy_diff'
    endif

    ! --------------- !
    ! Basic constants !
    ! --------------- !

    cpair     = cpairx
    rair      = rairx
    g         = gravx
    zvir      = zvirx
    latvap    = latvapx
    latice    = laticex
    latsub    = latvap + latice
    vk        = vkx
    ccon      = fak*sffrac*vk
    ntop_turb = ntop_eddy
    nbot_turb = nbot_eddy
    b123      = b1**(2._r8/3._r8)

    ! Set the square of the mixing lengths. Only for CAM3 HB PBL scheme.
    ! Not used for UW moist PBL. Used for free air eddy diffusivity.
#ifndef WRF_PORT 
    ! ml2 is never used currently as use_kvf is set to false
    allocate(ml2(pver+1))
    ml2(1:ntop_turb) = 0._r8
    do k = ntop_turb + 1, nbot_turb
       ml2(k) = 30.0_r8**2
    end do
    ml2(nbot_turb+1:pver+1) = 0._r8
#endif
    
    ! Initialize diffusion solver module

    call init_vdiff(r8, 1, rair, g, fieldlist_wet, fieldlist_dry, errstr

    ! Select the fields which will be diffused 

    if(vdiff_select(fieldlist_wet,'s').ne.'')   write(iulog,*) 'error: '
#ifdef WRF_PORT
        call wrf_message(iulog)
#endif 
    if(vdiff_select(fieldlist_wet,'q',1).ne.'') write(iulog,*) 'error: '
#ifdef WRF_PORT
        call wrf_message(iulog)
#endif 
    if(vdiff_select(fieldlist_wet,'u').ne.'')   write(iulog,*) 'error: '
#ifdef WRF_PORT
        call wrf_message(iulog)
#endif 
    if(vdiff_select(fieldlist_wet,'v').ne.'')   write(iulog,*) 'error: '
#ifdef WRF_PORT
        call wrf_message(iulog)
#endif 

    ! ------------------------------------------------------------------
    ! Writing outputs for detailed analysis of UW moist turbulence schem
    ! ------------------------------------------------------------------

    call addfld('UW_errorPBL',      'm2/s',    1,      'A',  'Error func
    call addfld('UW_n2',            's-2',     pver,   'A',  'Buoyancy F
    call addfld('UW_s2',            's-2',     pver,   'A',  'Shear Freq
    call addfld('UW_ri',            'no',      pver,   'A',  'Interface 
    call addfld('UW_sfuh',          'no',      pver,   'A',  'Upper-Half
    call addfld('UW_sflh',          'no',      pver,   'A',  'Lower-Half
    call addfld('UW_sfi',           'no',      pver+1, 'A',  'Interface 
    call addfld('UW_cldn',          'no',      pver,   'A',  'Cloud Frac
    call addfld('UW_qrl',           'g*W/m2',  pver,   'A',  'LW cooling
    call addfld('UW_ql',            'kg/kg',   pver,   'A',  'ql(LWC), L
    call addfld('UW_chu',           'g*kg/J',  pver+1, 'A',  'Buoyancy C
    call addfld('UW_chs',           'g*kg/J',  pver+1, 'A',  'Buoyancy C
    call addfld('UW_cmu',           'g/kg/kg', pver+1, 'A',  'Buoyancy C
    call addfld('UW_cms',           'g/kg/kg', pver+1, 'A',  'Buoyancy C
    call addfld('UW_tke',           'm2/s2',   pver+1, 'A',  'TKE, I',  
    call addfld('UW_wcap',          'm2/s2',   pver+1, 'A',  'Wcap, I', 
    call addfld('UW_bprod',         'm2/s3',   pver+1, 'A',  'Buoyancy p
    call addfld('UW_sprod',         'm2/s3',   pver+1, 'A',  'Shear prod
    call addfld('UW_kvh',           'm2/s',    pver+1, 'A',  'Eddy diffu
    call addfld('UW_kvm',           'm2/s',    pver+1, 'A',  'Eddy diffu
    call addfld('UW_pblh',          'm',       1,      'A',  'PBLH, 1', 
    call addfld('UW_pblhp',         'Pa',      1,      'A',  'PBLH press
    call addfld('UW_tpert',         'K',       1,      'A',  'Convective
    call addfld('UW_qpert',         'kg/kg',   1,      'A',  'Convective
    call addfld('UW_wpert',         'm/s',     1,      'A',  'Convective
    call addfld('UW_ustar',         'm/s',     1,      'A',  'Surface Fr
    call addfld('UW_tkes',          'm2/s2',   1,      'A',  'Surface TK
    call addfld('UW_minpblh',       'm',       1,      'A',  'Minimum PB
    call addfld('UW_turbtype',      'no',      pver+1, 'A',  'Interface 
    call addfld('UW_kbase_o',       'no',      ncvmax, 'A',  'Initial CL
    call addfld('UW_ktop_o',        'no',      ncvmax, 'A',  'Initial To
    call addfld('UW_ncvfin_o',      '#',       1,      'A',  'Initial To
    call addfld('UW_kbase_mg',      'no',      ncvmax, 'A',  'kbase afte
    call addfld('UW_ktop_mg',       'no',      ncvmax, 'A',  'ktop after
    call addfld('UW_ncvfin_mg',     '#',       1,      'A',  'ncvfin aft
    call addfld('UW_kbase_f',       'no',      ncvmax, 'A',  'Final kbas
    call addfld('UW_ktop_f',        'no',      ncvmax, 'A',  'Final ktop
    call addfld('UW_ncvfin_f',      '#',       1,      'A',  'Final ncvf
    call addfld('UW_wet',           'm/s',     ncvmax, 'A',  'Entrainmen
    call addfld('UW_web',           'm/s',     ncvmax, 'A',  'Entrainmen
    call addfld('UW_jtbu',          'm/s2',    ncvmax, 'A',  'Buoyancy j
    call addfld('UW_jbbu',          'm/s2',    ncvmax, 'A',  'Buoyancy j
    call addfld('UW_evhc',          'no',      ncvmax, 'A',  'Evaporativ
    call addfld('UW_jt2slv',        'J/kg',    ncvmax, 'A',  'slv jump f
    call addfld('UW_n2ht',          's-2',     ncvmax, 'A',  'n2 at just
    call addfld('UW_n2hb',          's-2',     ncvmax, 'A',  'n2 at just
    call addfld('UW_lwp',           'kg/m2',   ncvmax, 'A',  'LWP in the
    call addfld('UW_optdepth',      'no',      ncvmax, 'A',  'Optical de
    call addfld('UW_radfrac',       'no',      ncvmax, 'A',  'Fraction o
    call addfld('UW_radf',          'm2/s3',   ncvmax, 'A',  'Buoyancy p
    call addfld('UW_wstar',         'm/s',     ncvmax, 'A',  'Convective
    call addfld('UW_wstar3fact',    'no',      ncvmax, 'A',  'Enhancemen
    call addfld('UW_ebrk',          'm2/s2',   ncvmax, 'A',  'CL-average
    call addfld('UW_wbrk',          'm2/s2',   ncvmax, 'A',  'CL-average
    call addfld('UW_lbrk',          'm',       ncvmax, 'A',  'CL interna
    call addfld('UW_ricl',          'no',      ncvmax, 'A',  'CL-average
    call addfld('UW_ghcl',          'no',      ncvmax, 'A',  'CL-average
    call addfld('UW_shcl',          'no',      ncvmax, 'A',  'CL-average
    call addfld('UW_smcl',          'no',      ncvmax, 'A',  'CL-average
    call addfld('UW_gh',            'no',      pver+1, 'A',  'gh at all 
    call addfld('UW_sh',            'no',      pver+1, 'A',  'sh at all 
    call addfld('UW_sm',            'no',      pver+1, 'A',  'sm at all 
    call addfld('UW_ria',           'no',      pver+1, 'A',  'ri at all 
    call addfld('UW_leng',          'm/s',     pver+1, 'A',  'Turbulence

  return

  end subroutine init_eddy_diff

  !=====================================================================
  !                                                                     
  !=====================================================================
  
  subroutine compute_eddy_diff( lchnk  ,                                
                                pcols  , pver   , ncol     , t       , q
                                ql     , qi     , s        , rpdel   , c
                                z      , zi     , pmid     , pi      , u
                                taux   , tauy   , shflx    , qflx    , w
                                ustar  , pblh   , kvm_in   , kvh_in  , k
                                cgh    , cgs    , tpert    , qpert   , w
                                sprod  , sfi    , qsat     , kvinit  ,  
                                tauresx, tauresy, ksrftms  ,            
                                ipbl   , kpblh  , wstarPBL , turbtype, s
       
    !-------------------------------------------------------------------
    ! Purpose: Interface to compute eddy diffusivities.                 
    !          Eddy diffusivities are calculated in a fully implicit way
    !          through iteration process.                               
    ! Author:  Sungsu Park. August. 2006.                               
    !                       May.    2008.                               
    !-------------------------------------------------------------------
    use diffusion_solver, only: compute_vdiff
#ifndef WRF_PORT 
    use cam_history,      only: outfld, addfld, phys_decomp
  ! use physics_types,    only: physics_state
    use phys_debug_util,  only: phys_debug_col
    use time_manager,     only: is_first_step, get_nstep
#else
    use module_cam_support,   only: outfld, addfld, phys_decomp 
#endif

    implicit none

  ! type(physics_state)     :: state                     ! Physics state

    ! --------------- !
    ! Input Variables !
    ! --------------- ! 

    integer,  intent(in)    :: lchnk   
    integer,  intent(in)    :: pcols                     ! Number of atm
    integer,  intent(in)    :: pver                      ! Number of atm
    integer,  intent(in)    :: ncol                      ! Number of atm
    integer,  intent(in)    :: nturb                     ! Number of ite
    logical,  intent(in)    :: wstarent                  ! .true. means 
    logical,  intent(in)    :: kvinit                    ! 'true' means 
    real(r8), intent(in)    :: ztodt                     ! Physics integ
    real(r8), intent(in)    :: t(pcols,pver)             ! Temperature [
    real(r8), intent(in)    :: qv(pcols,pver)            ! Water vapor  
    real(r8), intent(in)    :: ql(pcols,pver)            ! Liquid water 
    real(r8), intent(in)    :: qi(pcols,pver)            ! Ice specific 
    real(r8), intent(in)    :: s(pcols,pver)             ! Dry static en
    real(r8), intent(in)    :: rpdel(pcols,pver)         ! 1./pdel where
    real(r8), intent(in)    :: cldn(pcols,pver)          ! Stratiform cl
    real(r8), intent(in)    :: qrl(pcols,pver)           ! LW cooling ra
    real(r8), intent(in)    :: wsedl(pcols,pver)         ! Sedimentation
    real(r8), intent(in)    :: z(pcols,pver)             ! Layer mid-poi
    real(r8), intent(in)    :: zi(pcols,pver+1)          ! Interface hei
    real(r8), intent(in)    :: pmid(pcols,pver)          ! Layer mid-poi
    real(r8), intent(in)    :: pi(pcols,pver+1)          ! Interface pre
    real(r8), intent(in)    :: u(pcols,pver)             ! Zonal velocit
    real(r8), intent(in)    :: v(pcols,pver)             ! Meridional ve
    real(r8), intent(in)    :: taux(pcols)               ! Zonal wind st
    real(r8), intent(in)    :: tauy(pcols)               ! Meridional wi
    real(r8), intent(in)    :: shflx(pcols)              ! Sensible heat
    real(r8), intent(in)    :: qflx(pcols)               ! Water vapor f
    real(r8), intent(in)    :: kvm_in(pcols,pver+1)      ! kvm saved fro
    real(r8), intent(in)    :: kvh_in(pcols,pver+1)      ! kvh saved fro
    real(r8), intent(in)    :: ksrftms(pcols)            ! Surface drag 

    ! ---------------- !
    ! Output Variables !
    ! ---------------- ! 

    real(r8), intent(out)   :: kvm_out(pcols,pver+1)     ! Eddy diffusiv
    real(r8), intent(out)   :: kvh_out(pcols,pver+1)     ! Eddy diffusiv
    real(r8), intent(out)   :: kvq(pcols,pver+1)         ! Eddy diffusiv
    real(r8), intent(out)   :: ustar(pcols)              ! Surface frict
    real(r8), intent(out)   :: pblh(pcols)               ! PBL top heigh
    real(r8), intent(out)   :: cgh(pcols,pver+1)         ! Counter-gradi
    real(r8), intent(out)   :: cgs(pcols,pver+1)         ! Counter-gradi
    real(r8), intent(out)   :: tpert(pcols)              ! Convective te
    real(r8), intent(out)   :: qpert(pcols)              ! Convective hu
    real(r8), intent(out)   :: wpert(pcols)              ! Turbulent vel
    real(r8), intent(out)   :: tke(pcols,pver+1)         ! Turbulent kin
    real(r8), intent(out)   :: bprod(pcols,pver+1)       ! Buoyancy prod
    real(r8), intent(out)   :: sprod(pcols,pver+1)       ! Shear product
    real(r8), intent(out)   :: sfi(pcols,pver+1)         ! Interfacial l
    real(r8), intent(out)   :: turbtype(pcols,pver+1)    ! Turbulence ty
    real(r8), intent(out)   :: sm_aw(pcols,pver+1)       ! Normalized Ga
                                                         ! This is 1 whe
    real(r8), intent(out)   :: ipbl(pcols)               ! If 1, PBL is 
    real(r8), intent(out)   :: kpblh(pcols)              ! Layer index c
    real(r8), intent(out)   :: wstarPBL(pcols)           ! Convective ve

    ! ---------------------- !
    ! Input-Output Variables !
    ! ---------------------- ! 

    real(r8), intent(inout) :: tauresx(pcols)            ! Residual stre
    real(r8), intent(inout) :: tauresy(pcols)            ! Stress mismat

    ! --------------- !
    ! Local Variables !
    ! --------------- !

    integer                    icol
    integer                    i, k, iturb, status
    integer,  external      :: qsat
    character(128)          :: errstring                 ! Error status 

    real(r8)                :: tautotx(pcols)            ! Total stress 
    real(r8)                :: tautoty(pcols)            ! Total stress 
    real(r8)                :: kvf(pcols,pver+1)         ! Free atmosphe
    real(r8)                :: kvm(pcols,pver+1)         ! Eddy diffusiv
    real(r8)                :: kvh(pcols,pver+1)         ! Eddy diffusiv
    real(r8)                :: kvm_preo(pcols,pver+1)    ! Eddy diffusiv
    real(r8)                :: kvh_preo(pcols,pver+1)    ! Eddy diffusiv
    real(r8)                :: kvm_pre(pcols,pver+1)     ! Eddy diffusiv
    real(r8)                :: kvh_pre(pcols,pver+1)     ! Eddy diffusiv
    real(r8)                :: errorPBL(pcols)           ! Error functio
    real(r8)                :: s2(pcols,pver)            ! Shear squared
    real(r8)                :: n2(pcols,pver)            ! Buoyancy freq
    real(r8)                :: ri(pcols,pver)            ! Richardson nu
    real(r8)                :: pblhp(pcols)              ! PBL top press
    real(r8)                :: minpblh(pcols)            ! Minimum PBL h

    real(r8)                :: qt(pcols,pver)            ! Total specifi
    real(r8)                :: sfuh(pcols,pver)          ! Saturation fr
    real(r8)                :: sflh(pcols,pver)          ! Saturation fr
    real(r8)                :: sl(pcols,pver)            ! Liquid water 
    real(r8)                :: slv(pcols,pver)           ! Liquid water 
    real(r8)                :: slslope(pcols,pver)       ! Slope of 'sl'
    real(r8)                :: qtslope(pcols,pver)       ! Slope of 'qt'
    real(r8)                :: rrho(pcols)               ! Density at th
    real(r8)                :: qvfd(pcols,pver)          ! Specific humi
    real(r8)                :: tfd(pcols,pver)           ! Temperature f
    real(r8)                :: slfd(pcols,pver)          ! Liquid static
    real(r8)                :: qtfd(pcols,pver)          ! Total specifi
    real(r8)                :: qlfd(pcols,pver)          ! Liquid water 
    real(r8)                :: ufd(pcols,pver)           ! U-wind for di
    real(r8)                :: vfd(pcols,pver)           ! V-wind for di

    ! Buoyancy coefficients : w'b' = ch * w'sl' + cm * w'qt'

    real(r8)                :: chu(pcols,pver+1)         ! Heat buoyancy
    real(r8)                :: chs(pcols,pver+1)         ! Heat buoyancy
    real(r8)                :: cmu(pcols,pver+1)         ! Moisture buoy
    real(r8)                :: cms(pcols,pver+1)         ! Moisture buoy

    real(r8)                :: jnk1d(pcols)
    real(r8)                :: jnk2d(pcols,pver+1)  
    real(r8)                :: zero(pcols)
    real(r8)                :: zero2d(pcols,pver+1)
    real(r8)                :: es(1)                     ! Saturation va
    real(r8)                :: qs(1)                     ! Saturation sp
    real(r8)                :: gam(1)                    ! (L/cp)*dqs/dT
    real(r8)                :: ep2, templ, temps

    ! ------------------------------- !
    ! Variables for diagnostic output !
    ! ------------------------------- !

    real(r8)                :: tkes(pcols)               ! TKE at surfac
    real(r8)                :: kbase_o(pcols,ncvmax)     ! Original exte
    real(r8)                :: ktop_o(pcols,ncvmax)      ! Original exte
    real(r8)                :: ncvfin_o(pcols)           ! Original numb
    real(r8)                :: kbase_mg(pcols,ncvmax)    ! 'kbase' after
    real(r8)                :: ktop_mg(pcols,ncvmax)     ! 'ktop' after 
    real(r8)                :: ncvfin_mg(pcols)          ! 'ncvfin' afte
    real(r8)                :: kbase_f(pcols,ncvmax)     ! Final 'kbase'
    real(r8)                :: ktop_f(pcols,ncvmax)      ! Final 'ktop' 
    real(r8)                :: ncvfin_f(pcols)           ! Final 'ncvfin
    real(r8)                :: wet(pcols,ncvmax)         ! Entrainment r
    real(r8)                :: web(pcols,ncvmax)         ! Entrainment r
    real(r8)                :: jtbu(pcols,ncvmax)        ! Buoyancy jump
    real(r8)                :: jbbu(pcols,ncvmax)        ! Buoyancy jump
    real(r8)                :: evhc(pcols,ncvmax)        ! Evaporative e
    real(r8)                :: jt2slv(pcols,ncvmax)      ! Jump of slv (
    real(r8)                :: n2ht(pcols,ncvmax)        ! n2 defined at
    real(r8)                :: n2hb(pcols,ncvmax)        ! n2 defined at
    real(r8)                :: lwp(pcols,ncvmax)         ! LWP in the CL
    real(r8)                :: opt_depth(pcols,ncvmax)   ! Optical depth
    real(r8)                :: radinvfrac(pcols,ncvmax)  ! Fraction of r
    real(r8)                :: radf(pcols,ncvmax)        ! Buoyancy prod
    real(r8)                :: wstar(pcols,ncvmax)       ! Convective ve
    real(r8)                :: wstar3fact(pcols,ncvmax)  ! Enhancement o
    real(r8)                :: ebrk(pcols,ncvmax)        ! Net mean TKE 
    real(r8)                :: wbrk(pcols,ncvmax)        ! Net mean norm
    real(r8)                :: lbrk(pcols,ncvmax)        ! Energetic int
    real(r8)                :: ricl(pcols,ncvmax)        ! CL internal m
    real(r8)                :: ghcl(pcols,ncvmax)        ! Half of norma
    real(r8)                :: shcl(pcols,ncvmax)        ! Galperin inst
    real(r8)                :: smcl(pcols,ncvmax)        ! Galperin inst
    real(r8)                :: ghi(pcols,pver+1)         ! Half of norma
    real(r8)                :: shi(pcols,pver+1)         ! Galperin inst
    real(r8)                :: smi(pcols,pver+1)         ! Galperin inst
    real(r8)                :: rii(pcols,pver+1)         ! Interfacial R
    real(r8)                :: lengi(pcols,pver+1)       ! Turbulence le
    real(r8)                :: wcap(pcols,pver+1)        ! Normalized TK

    ! ---------- !
    ! Initialize !
    ! ---------- !

    zero(:)     = 0._r8
    zero2d(:,:) = 0._r8

    ! ----------------------- !
    ! Main Computation Begins ! 
    ! ----------------------- !

    ufd(:ncol,:)  = u(:ncol,:)
    vfd(:ncol,:)  = v(:ncol,:)
    tfd(:ncol,:)  = t(:ncol,:)
    qvfd(:ncol,:) = qv(:ncol,:)
    qlfd(:ncol,:) = ql(:ncol,:)
    
    do iturb = 1, nturb

     ! Compute total stress by including 'tms'.
     ! Here, in computing 'tms', we can use either iteratively changed '
     ! initially given 'u,v' to the PBL scheme. Note that normal stress,
     ! are not changed by iteration. In order to treat 'tms' in a fully 
     ! I am using updated wind, here.

       tautotx(:ncol) = taux(:ncol) - ksrftms(:ncol) * ufd(:ncol,pver)
       tautoty(:ncol) = tauy(:ncol) - ksrftms(:ncol) * vfd(:ncol,pver)

     ! Calculate (qt,sl,n2,s2,ri) from a given set of (t,qv,ql,qi,u,v)

       call trbintd( &
                     pcols    , pver    , ncol  , z       , ufd     , vf
                     tautotx  , tautoty , ustar , rrho    , s2      , n2
                     pi       , cldn    , qtfd  , qvfd    , qlfd    , qi
                     sflh     , slfd    , slv   , slslope , qtslope , ch
                     cmu      , minpblh , qsat )

     ! Save initial (i.e., before iterative diffusion) profile of (qt,sl
     ! Only necessary for (qt,sl) not (u,v) because (qt,sl) are newly ca

       if( iturb .eq. 1 ) then
           qt(:ncol,:) = qtfd(:ncol,:)
           sl(:ncol,:) = slfd(:ncol,:)
       endif

     ! Get free atmosphere exchange coefficients. This 'kvf' is not used
#ifndef WRF_PORT
       call austausch_atm( pcols, pver, ncol, ri, s2, kvf )
#else
       if(use_kvf)call austausch_atm( pcols, pver, ncol, ri, s2, kvf )
#endif

     ! Initialize kvh/kvm to send to caleddy, depending on model timeste
     ! This is necessary for 'wstar-based' entrainment closure.

       if( iturb .eq. 1 ) then
           if( kvinit ) then
           ! First iteration of first model timestep : Use free troposph
             if( use_kvf ) then
                 kvh(:ncol,:) = kvf(:ncol,:)
                 kvm(:ncol,:) = kvf(:ncol,:)
             else
                 kvh(:ncol,:) = 0._r8
                 kvm(:ncol,:) = 0._r8
             endif
           else
             ! First iteration on any model timestep except the first : 
             kvh(:ncol,:) = kvh_in(:ncol,:)
             kvm(:ncol,:) = kvm_in(:ncol,:)
           endif
       else
        ! Not the first iteration : Use from previous iteration
          kvh(:ncol,:) = kvh_out(:ncol,:)
          kvm(:ncol,:) = kvm_out(:ncol,:)
       endif

     ! Calculate eddy diffusivity (kvh_out,kvm_out) and (tke,bprod,sprod
     ! a given (kvh,kvm) which are used only for initializing (bprod,spr
     ! the first part of caleddy. (bprod,sprod) are fully updated at the
     ! caleddy after calculating (kvh_out,kvm_out) 

       call caleddy( pcols     , pver      , ncol      ,                
                     slfd      , qtfd      , qlfd      , slv      ,ufd  
                     vfd       , pi        , z         , zi       ,     
                     qflx      , shflx     , slslope   , qtslope  ,     
                     chu       , chs       , cmu       , cms      ,sfuh 
                     sflh      , n2        , s2        , ri       ,rrho 
                     pblh      , ustar     ,                            
                     kvh       , kvm       , kvh_out   , kvm_out  ,     
                     tpert     , qpert     , qrl       , kvf      , tke 
                     wstarent  , bprod     , sprod     , minpblh  , wper
                     tkes      , turbtype  , sm_aw     ,                
                     kbase_o   , ktop_o    , ncvfin_o  ,                
                     kbase_mg  , ktop_mg   , ncvfin_mg ,                
                     kbase_f   , ktop_f    , ncvfin_f  ,                
                     wet       , web       , jtbu      , jbbu     ,     
                     evhc      , jt2slv    , n2ht      , n2hb     ,     
                     lwp       , opt_depth , radinvfrac, radf     ,     
                     wstar     , wstar3fact,                            
                     ebrk      , wbrk      , lbrk      , ricl     , ghcl
                     shcl      , smcl      , ghi       , shi      , smi 
                     rii       , lengi     , wcap      , pblhp    , cldn
                     ipbl      , kpblh     , wsedl )

     ! Calculate errorPBL to check whether PBL produced convergent solut

       if( iturb .eq. nturb ) then
           do i = 1, ncol
              errorPBL(i) = 0._r8 
              do k = 1, pver
                 errorPBL(i) = errorPBL(i) + ( kvh(i,k) - kvh_out(i,k) )
              end do 
              errorPBL(i) = sqrt(errorPBL(i)/pver)
           end do
       end if

     ! Eddy diffusivities which will be used for the initialization of (
     ! sprod) in 'caleddy' at the next iteration step.

       if( iturb .gt. 1 .and. iturb .lt. nturb ) then
           kvm_out(:ncol,:) = lambda * kvm_out(:ncol,:) + ( 1._r8 - lamb
           kvh_out(:ncol,:) = lambda * kvh_out(:ncol,:) + ( 1._r8 - lamb
       endif

     ! Set nonlocal terms to zero for flux diagnostics, since not used b

       cgh(:ncol,:) = 0._r8
       cgs(:ncol,:) = 0._r8      

       if( iturb .lt. nturb ) then

         ! Each time we diffuse the original state

           slfd(:ncol,:)  = sl(:ncol,:)
           qtfd(:ncol,:)  = qt(:ncol,:)
           ufd(:ncol,:)   = u(:ncol,:)
           vfd(:ncol,:)   = v(:ncol,:)

         ! Diffuse initial profile of each time step using a given (kvh_
         ! In the below 'compute_vdiff', (slfd,qtfd,ufd,vfd) are 'inout'

           call compute_vdiff( lchnk   ,                                
                               pcols   , pver     , 1        , ncol     
                               pi      , rpdel    , t        , ztodt    
                               tauy    , shflx    , qflx     , ntop_turb
                               kvh_out , kvm_out  , kvh_out  , cgs      
                               zi      , ksrftms  , zero     , fieldlist
                               ufd     , vfd      , qtfd     , slfd     
                               jnk1d   , jnk1d    , jnk2d    , jnk1d    
                               tauresx , tauresy  , 0        , .false. )

         ! Retrieve (tfd,qvfd,qlfd) from (slfd,qtfd) in order to 
         ! use 'trbintd' at the next iteration.
          
          do k = 1, pver
             do i = 1, ncol
              ! ----------------------------------------------------- ! 
              ! Compute the condensate 'qlfd' in the updated profiles !
              ! ----------------------------------------------------- ! 
              ! Option.1 : Assume grid-mean condensate is homogeneously 
              !            This should bs used if 'pseudodiff = .false.'
              ! Modification : Need to be check whether below is correct
              !                I should understand why the variation of 
                templ     = ( slfd(i,k) - g*z(i,k) ) / cpair
                status    =   qsat( templ, pmid(i,k), es(1), qs(1), gam(
                ep2       =  .622_r8 
                temps     =   templ + ( qtfd(i,k) - qs(1) ) / ( cpair / 
                status    =   qsat( temps, pmid(i,k), es(1), qs(1), gam(
                qlfd(i,k) =   max( qtfd(i,k) - qi(i,k) - qs(1) ,0._r8 )
              ! Option.2 : Assume condensate is not diffused by the mois
              !            This should bs used if 'pseudodiff = .true.' 
              ! qlfd(i,k) = ql(i,k)
              ! ----------------------------- !
              ! Compute the other 'qvfd, tfd' ! 
              ! ----------------------------- !
                qvfd(i,k) = max( 0._r8, qtfd(i,k) - qi(i,k) - qlfd(i,k) 
                tfd(i,k)  = ( slfd(i,k) + latvap * qlfd(i,k) + latsub * 
             end do
          end do
       endif

     ! Debug 
     ! icol = phys_debug_col(lchnk) 
     ! if( icol > 0 .and. get_nstep() .ge. 1 ) then
     !     write(iulog,*) ' '
     !     write(iulog,*) 'eddy_diff debug at the end of iteration' 
     !     write(iulog,*) 't,     qv,     ql,     cld,     u,     v'
     !     do k = pver-3, pver
     !        write (iulog,*) k, tfd(icol,k), qvfd(icol,k), qlfd(icol,k)
     !     end do
     ! endif
     ! Debug

    end do  ! End of 'iturb' iteration

    kvq(:ncol,:) = kvh_out(:ncol,:)

  ! Compute 'wstar' within the PBL for use in the future convection sche

    do i = 1, ncol
       if( ipbl(i) .eq. 1._r8 ) then 
           wstarPBL(i) = max( 0._r8, wstar(i,1) )
       else
           wstarPBL(i) = 0._r8
       endif
    end do

    ! --------------------------------------------------------------- !
    ! Writing for detailed diagnostic analysis of UW moist PBL scheme !
    ! --------------------------------------------------------------- !

    call outfld( 'UW_errorPBL',    errorPBL,   pcols,   lchnk )

    call outfld( 'UW_n2',          n2,         pcols,   lchnk )
    call outfld( 'UW_s2',          s2,         pcols,   lchnk )
    call outfld( 'UW_ri',          ri,         pcols,   lchnk )

    call outfld( 'UW_sfuh',        sfuh,       pcols,   lchnk )
    call outfld( 'UW_sflh',        sflh,       pcols,   lchnk )
    call outfld( 'UW_sfi',         sfi,        pcols,   lchnk )

    call outfld( 'UW_cldn',        cldn,       pcols,   lchnk )
    call outfld( 'UW_qrl',         qrl,        pcols,   lchnk )
    call outfld( 'UW_ql',          qlfd,       pcols,   lchnk )

    call outfld( 'UW_chu',         chu,        pcols,   lchnk )
    call outfld( 'UW_chs',         chs,        pcols,   lchnk )
    call outfld( 'UW_cmu',         cmu,        pcols,   lchnk )
    call outfld( 'UW_cms',         cms,        pcols,   lchnk )

    call outfld( 'UW_tke',         tke,        pcols,   lchnk )
    call outfld( 'UW_wcap',        wcap,       pcols,   lchnk )
    call outfld( 'UW_bprod',       bprod,      pcols,   lchnk )
    call outfld( 'UW_sprod',       sprod,      pcols,   lchnk )

    call outfld( 'UW_kvh',         kvh_out,    pcols,   lchnk )
    call outfld( 'UW_kvm',         kvm_out,    pcols,   lchnk )

    call outfld( 'UW_pblh',        pblh,       pcols,   lchnk )
    call outfld( 'UW_pblhp',       pblhp,      pcols,   lchnk )
    call outfld( 'UW_tpert',       tpert,      pcols,   lchnk )
    call outfld( 'UW_qpert',       qpert,      pcols,   lchnk )
    call outfld( 'UW_wpert',       wpert,      pcols,   lchnk )

    call outfld( 'UW_ustar',       ustar,      pcols,   lchnk )
    call outfld( 'UW_tkes',        tkes,       pcols,   lchnk )
    call outfld( 'UW_minpblh',     minpblh,    pcols,   lchnk )

    call outfld( 'UW_turbtype',    turbtype,   pcols,   lchnk )

    call outfld( 'UW_kbase_o',     kbase_o,    pcols,   lchnk )
    call outfld( 'UW_ktop_o',      ktop_o,     pcols,   lchnk )
    call outfld( 'UW_ncvfin_o',    ncvfin_o,   pcols,   lchnk )

    call outfld( 'UW_kbase_mg',    kbase_mg,   pcols,   lchnk )
    call outfld( 'UW_ktop_mg',     ktop_mg,    pcols,   lchnk )
    call outfld( 'UW_ncvfin_mg',   ncvfin_mg,  pcols,   lchnk )

    call outfld( 'UW_kbase_f',     kbase_f,    pcols,   lchnk )
    call outfld( 'UW_ktop_f',      ktop_f,     pcols,   lchnk )
    call outfld( 'UW_ncvfin_f',    ncvfin_f,   pcols,   lchnk ) 

    call outfld( 'UW_wet',         wet,        pcols,   lchnk )
    call outfld( 'UW_web',         web,        pcols,   lchnk )
    call outfld( 'UW_jtbu',        jtbu,       pcols,   lchnk )
    call outfld( 'UW_jbbu',        jbbu,       pcols,   lchnk )
    call outfld( 'UW_evhc',        evhc,       pcols,   lchnk )
    call outfld( 'UW_jt2slv',      jt2slv,     pcols,   lchnk )
    call outfld( 'UW_n2ht',        n2ht,       pcols,   lchnk )
    call outfld( 'UW_n2hb',        n2hb,       pcols,   lchnk )
    call outfld( 'UW_lwp',         lwp,        pcols,   lchnk )
    call outfld( 'UW_optdepth',    opt_depth,  pcols,   lchnk )
    call outfld( 'UW_radfrac',     radinvfrac, pcols,   lchnk )
    call outfld( 'UW_radf',        radf,       pcols,   lchnk )
    call outfld( 'UW_wstar',       wstar,      pcols,   lchnk )
    call outfld( 'UW_wstar3fact',  wstar3fact, pcols,   lchnk )
    call outfld( 'UW_ebrk',        ebrk,       pcols,   lchnk )
    call outfld( 'UW_wbrk',        wbrk,       pcols,   lchnk )
    call outfld( 'UW_lbrk',        lbrk,       pcols,   lchnk )
    call outfld( 'UW_ricl',        ricl,       pcols,   lchnk )
    call outfld( 'UW_ghcl',        ghcl,       pcols,   lchnk )
    call outfld( 'UW_shcl',        shcl,       pcols,   lchnk )
    call outfld( 'UW_smcl',        smcl,       pcols,   lchnk )

    call outfld( 'UW_gh',          ghi,        pcols,   lchnk )
    call outfld( 'UW_sh',          shi,        pcols,   lchnk )
    call outfld( 'UW_sm',          smi,        pcols,   lchnk )
    call outfld( 'UW_ria',         rii,        pcols,   lchnk )
    call outfld( 'UW_leng',        lengi,      pcols,   lchnk )

    return
    
  end subroutine compute_eddy_diff

  !=====================================================================
  !                                                                     
  !=====================================================================
  
  subroutine sfdiag( pcols   , pver    , ncol    , qt      , ql      , s
                     pi      , pm      , zi      , cld     , sfi     , s
                     sflh    , slslope , qtslope , qsat )
    !-------------------------------------------------------------------
    !                                                                   
    ! Purpose: Interface for calculating saturation fractions  at upper 
    !          lower-half layers, & interfaces for use by turbulence sch
    !                                                                   
    ! Method : Various but 'l' should be chosen for consistency.        
    !                                                                   
    ! Author : B. Stevens and C. Bretherton (August 2000)               
    !          Sungsu Park. August 2006.                                
    !                       May.   2008.                                
    !                                                                   
    ! S.Park : The computed saturation fractions are repeatedly         
    !          used to compute buoyancy coefficients in'trbintd' & 'cale
    !-------------------------------------------------------------------

    implicit none       

    ! --------------- !
    ! Input arguments !
    ! --------------- !

    integer,  external    :: qsat

    integer,  intent(in)  :: pcols               ! Number of atmospheric
    integer,  intent(in)  :: pver                ! Number of atmospheric
    integer,  intent(in)  :: ncol                ! Number of atmospheric

    real(r8), intent(in)  :: sl(pcols,pver)      ! Liquid water static e
    real(r8), intent(in)  :: qt(pcols,pver)      ! Total water specific 
    real(r8), intent(in)  :: ql(pcols,pver)      ! Liquid water specific
    real(r8), intent(in)  :: pi(pcols,pver+1)    ! Interface pressures [
    real(r8), intent(in)  :: pm(pcols,pver)      ! Layer mid-point press
    real(r8), intent(in)  :: zi(pcols,pver+1)    ! Interface heights [ m
    real(r8), intent(in)  :: cld(pcols,pver)     ! Stratiform cloud frac
    real(r8), intent(in)  :: slslope(pcols,pver) ! Slope of 'sl' in each
    real(r8), intent(in)  :: qtslope(pcols,pver) ! Slope of 'qt' in each

    ! ---------------- !
    ! Output arguments !
    ! ---------------- !

    real(r8), intent(out) :: sfi(pcols,pver+1)   ! Interfacial layer sat
    real(r8), intent(out) :: sfuh(pcols,pver)    ! Saturation fraction i
    real(r8), intent(out) :: sflh(pcols,pver)    ! Saturation fraction i

    ! --------------- !
    ! Local Variables !
    ! --------------- !

    integer               :: i                   ! Longitude index
    integer               :: k                   ! Vertical index
    integer               :: km1                 ! k-1
    integer               :: status              ! Status returned by fu
    real(r8)              :: sltop, slbot        ! sl at top/bot of grid
    real(r8)              :: qttop, qtbot        ! qt at top/bot of grid
    real(r8)              :: tltop(1), tlbot(1)  ! Liquid water temperat
    real(r8)              :: qxtop, qxbot        ! Sat excess at top/bot
    real(r8)              :: qxm                 ! Sat excess at midpoin
    real(r8)              :: es(1)               ! Saturation vapor pres
    real(r8)              :: qs(1)               ! Saturation spec. humi
    real(r8)              :: gam(1)              ! (L/cp)*dqs/dT
    real(r8)              :: cldeff(pcols,pver)  ! Effective Cloud Fract

    ! ----------------------- !
    ! Main Computation Begins ! 
    ! ----------------------- !

    sfi(1:ncol,:)    = 0._r8
    sfuh(1:ncol,:)   = 0._r8
    sflh(1:ncol,:)   = 0._r8
    cldeff(1:ncol,:) = 0._r8

    select case (sftype)
    case ('d')
       ! ---------------------------------------------------------------
       ! Simply use the given stratus fraction ('horizontal' cloud parti
       ! ---------------------------------------------------------------
       do k = ntop_turb + 1, nbot_turb
          km1 = k - 1
          do i = 1, ncol
             sfuh(i,k) = cld(i,k)
             sflh(i,k) = cld(i,k)
             sfi(i,k)  = 0.5_r8 * ( sflh(i,km1) + min( sflh(i,km1), sfuh
          end do
       end do
       do i = 1, ncol
          sfi(i,pver+1) = sflh(i,pver) 
       end do
    case ('l')
       ! ------------------------------------------ !
       ! Use modified stratus fraction partitioning !
       ! ------------------------------------------ !
       do k = ntop_turb + 1, nbot_turb
          km1 = k - 1
          do i = 1, ncol
             cldeff(i,k) = cld(i,k)
             sfuh(i,k)   = cld(i,k)
             sflh(i,k)   = cld(i,k)
             if( ql(i,k) .lt. qmin ) then
                 sfuh(i,k) = 0._r8
                 sflh(i,k) = 0._r8
             end if
           ! Modification : The contribution of ice should be carefully 
             if( choice_evhc .eq. 'ramp' .or. choice_radf .eq. 'ramp' ) 
                 cldeff(i,k) = cld(i,k) * min( ql(i,k) / qmin, 1._r8 )
                 sfuh(i,k)   = cldeff(i,k)
                 sflh(i,k)   = cldeff(i,k)
             elseif( choice_evhc .eq. 'maxi' .or. choice_radf .eq. 'maxi
                 cldeff(i,k) = cld(i,k)
                 sfuh(i,k)   = cldeff(i,k)
                 sflh(i,k)   = cldeff(i,k)
             endif
           ! At the stratus top, take the minimum interfacial saturation
             sfi(i,k) = 0.5_r8 * ( sflh(i,km1) + min( sfuh(i,k), sflh(i,
           ! Modification : Currently sfi at the top and surface interfa
           !                Also, sfuh and sflh in the top model layer i
           !                However, I may need to set 
           !                         do i = 1, ncol
           !                            sfi(i,pver+1) = sflh(i,pver) 
           !                         end do
           !                for treating surface-based fog. 
           ! OK. I added below block similar to the other cases.
          end do
       end do
       do i = 1, ncol
          sfi(i,pver+1) = sflh(i,pver)
       end do
    case ('u')
       ! ---------------------------------------------------------------
       ! Use unsaturated buoyancy - since sfi, sfuh, sflh have already b
       ! nothing more need be done for this case.                       
       ! ---------------------------------------------------------------
    case ('z')
       ! ---------------------------------------------------------------
       ! Calculate saturation fraction based on whether the air just abo
       ! below the interface is saturated, i.e. with vertical cloud part
       ! The saturation fraction of the interfacial layer between mid-po
       ! k+1 is computed by averaging the saturation fraction   of the h
       ! above and below the interface,  with a special provision   for 
       ! (more cloud in the half-layer below than in the half-layer abov
       ! half-layer, vertical partitioning of  cloud based on the slopes
       ! above is used.     Loop down through the layers, computing the 
       ! fraction in each half-layer (sfuh for upper half, sflh for lowe
       ! Once sfuh(i,k) is computed, use with sflh(i,k-1) to determine  
       ! fraction sfi(i,k) for interfacial layer k-0.5.                 
       ! This is 'not' chosen for full consistent treatment of stratus f
       ! all physics schemes.                                           
       ! ---------------------------------------------------------------
       do k = ntop_turb + 1, nbot_turb
          km1 = k - 1
          do i = 1, ncol
           ! Compute saturation excess at the mid-point of layer k
             sltop    = sl(i,k) + slslope(i,k) * ( pi(i,k) - pm(i,k) )  
             qttop    = qt(i,k) + qtslope(i,k) * ( pi(i,k) - pm(i,k) )
             tltop(1) = ( sltop - g * zi(i,k) ) / cpair 
             status   = qsat( tltop(1), pi(i,k), es(1), qs(1), gam(1), 1
             qxtop    = qttop - qs(1) 
             slbot    = sl(i,k) + slslope(i,k) * ( pi(i,k+1) - pm(i,k) )
             qtbot    = qt(i,k) + qtslope(i,k) * ( pi(i,k+1) - pm(i,k) )
             tlbot(1) = ( slbot - g * zi(i,k+1) ) / cpair 
             status   = qsat( tlbot(1), pi(i,k+1), es(1), qs(1), gam(1),
             qxbot    = qtbot - qs(1) 
             qxm      = qxtop + ( qxbot - qxtop ) * ( pm(i,k) - pi(i,k) 
           ! Find the saturation fraction sfuh(i,k) of the upper half of
             if( ( qxtop .lt. 0._r8 ) .and. ( qxm .lt. 0._r8 ) ) then
                   sfuh(i,k) = 0._r8 
             else if( ( qxtop .gt. 0._r8 ) .and. ( qxm .gt. 0._r8 ) ) th
                   sfuh(i,k) = 1._r8  
             else ! Either qxm < 0 and qxtop > 0 or vice versa
                   sfuh(i,k) = max( qxtop, qxm ) / abs( qxtop - qxm )
             end if
           ! Combine with sflh(i) (still for layer k-1) to get interfac 
             sfi(i,k) = 0.5_r8 * ( sflh(i,k-1) + min( sflh(i,k-1), sfuh(
           ! Update sflh to be for the lower half of layer k.           
             if( ( qxbot .lt. 0._r8 ) .and. ( qxm .lt. 0._r8 ) ) then
                   sflh(i,k) = 0._r8 
             else if( ( qxbot .gt. 0._r8 ) .and. ( qxm .gt. 0._r8 ) ) th
                   sflh(i,k) = 1._r8 
             else ! Either qxm < 0 and qxbot > 0 or vice versa
                   sflh(i,k) = max( qxbot, qxm ) / abs( qxbot - qxm )
             end if
          end do  ! i
       end do ! k
       do i = 1, ncol
          sfi(i,pver+1) = sflh(i,pver)  ! Saturation fraction in the low
       end do
    end select

  return
  end subroutine sfdiag
  
  !=====================================================================
  !                                                                     
  !=====================================================================
 
  subroutine trbintd( pcols   , pver    , ncol    ,                     
                      z       , u       , v       ,                     
                      t       , pmid    , taux    ,                     
                      tauy    , ustar   , rrho    ,                     
                      s2      , n2      , ri      ,                     
                      zi      , pi      , cld     ,                     
                      qt      , qv      , ql      , qi      , sfi     , 
                      sflh    , sl      , slv     , slslope , qtslope , 
                      chs     , chu     , cms     , cmu     , minpblh , 
    !-------------------------------------------------------------------
    ! Purpose: Calculate buoyancy coefficients at all interfaces includi
    !          surface. Also, computes the profiles of ( sl,qt,n2,s2,ri 
    !          Note that (n2,s2,ri) are defined at each interfaces excep
    !          surface.                                                 
    !                                                                   
    ! Author: B. Stevens  ( Extracted from pbldiff, August, 2000 )      
    !         Sungsu Park ( August 2006, May. 2008 )                    
    !-------------------------------------------------------------------

    implicit none

    ! --------------- !
    ! Input arguments !
    ! --------------- !

    integer,  intent(in)  :: pcols                            ! Number o
    integer,  intent(in)  :: pver                             ! Number o
    integer,  intent(in)  :: ncol                             ! Number o
    real(r8), intent(in)  :: z(pcols,pver)                    ! Layer mi
    real(r8), intent(in)  :: u(pcols,pver)                    ! Layer mi
    real(r8), intent(in)  :: v(pcols,pver)                    ! Layer mi
    real(r8), intent(in)  :: t(pcols,pver)                    ! Layer mi
    real(r8), intent(in)  :: pmid(pcols,pver)                 ! Layer mi
    real(r8), intent(in)  :: taux(pcols)                      ! Surface 
    real(r8), intent(in)  :: tauy(pcols)                      ! Surface 
    real(r8), intent(in)  :: zi(pcols,pver+1)                 ! Interfac
    real(r8), intent(in)  :: pi(pcols,pver+1)                 ! Interfac
    real(r8), intent(in)  :: cld(pcols,pver)                  ! Stratus 
    real(r8), intent(in)  :: qv(pcols,pver)                   ! Water va
    real(r8), intent(in)  :: ql(pcols,pver)                   ! Liquid w
    real(r8), intent(in)  :: qi(pcols,pver)                   ! Ice wate
    integer,  external    :: qsat

    ! ---------------- !
    ! Output arguments !
    ! ---------------- !

    real(r8), intent(out) :: ustar(pcols)                     ! Surface 
    real(r8), intent(out) :: s2(pcols,pver)                   ! Interfac
    real(r8), intent(out) :: n2(pcols,pver)                   ! Interfac
    real(r8), intent(out) :: ri(pcols,pver)                   ! Interfac
 
    real(r8), intent(out) :: qt(pcols,pver)                   ! Total sp
    real(r8), intent(out) :: sfi(pcols,pver+1)                ! Interfac
    real(r8), intent(out) :: sfuh(pcols,pver)                 ! Saturati
    real(r8), intent(out) :: sflh(pcols,pver)                 ! Saturati
    real(r8), intent(out) :: sl(pcols,pver)                   ! Liquid w
    real(r8), intent(out) :: slv(pcols,pver)                  ! Liquid w
   
    real(r8), intent(out) :: chu(pcols,pver+1)                ! Heat buo
    real(r8), intent(out) :: chs(pcols,pver+1)                ! heat buo
    real(r8), intent(out) :: cmu(pcols,pver+1)                ! Moisture
    real(r8), intent(out) :: cms(pcols,pver+1)                ! Moisture
    real(r8), intent(out) :: slslope(pcols,pver)              ! Slope of
    real(r8), intent(out) :: qtslope(pcols,pver)              ! Slope of
    real(r8), intent(out) :: rrho(pcols)                      ! 1./botto
    real(r8), intent(out) :: minpblh(pcols)                   ! Minimum 
 
    ! --------------- !
    ! Local Variables !
    ! --------------- ! 

    integer               :: i                                ! Longitud
    integer               :: k, km1                           ! Level in
    integer               :: status                           ! Status r

    real(r8)              :: qs(pcols,pver)                   ! Saturati
    real(r8)              :: es(pcols,pver)                   ! Saturati
    real(r8)              :: gam(pcols,pver)                  ! (l/cp)*(
    real(r8)              :: rdz                              ! 1 / (del
    real(r8)              :: dsldz                            ! 'delta s
    real(r8)              :: dqtdz                            ! 'delta q
    real(r8)              :: ch                               ! 'sfi' we
    real(r8)              :: cm                               ! 'sfi' we
    real(r8)              :: bfact                            ! Buoyancy
    real(r8)              :: product                          ! Intermed
    real(r8)              :: dsldp_a, dqtdp_a                 ! Slopes a
    real(r8)              :: dsldp_b(pcols), dqtdp_b(pcols)   ! Slopes a

    ! ----------------------- !
    ! Main Computation Begins !
    ! ----------------------- !

    ! Compute ustar, and kinematic surface fluxes from surface energy fl

    do i = 1, ncol
       rrho(i)    = rair * t(i,pver) / pmid(i,pver)
       ustar(i)   = max( sqrt( sqrt( taux(i)**2 + tauy(i)**2 ) * rrho(i)
       minpblh(i) = 100.0_r8 * ustar(i)                       ! By const
    end do

    ! Calculate conservative scalars (qt,sl,slv) and buoyancy coefficien
    ! Note that 'ntop_turb = 1', 'nbot_turb = pver'

    do k = ntop_turb, nbot_turb
       status = qsat( t(1,k), pmid(1,k), es(1,k), qs(1,k), gam(1,k), nco
       do i = 1, ncol
          qt(i,k)  = qv(i,k) + ql(i,k) + qi(i,k) 
          sl(i,k)  = cpair * t(i,k) + g * z(i,k) - latvap * ql(i,k) - la
          slv(i,k) = sl(i,k) * ( 1._r8 + zvir * qt(i,k) )
        ! Thermodynamic coefficients for buoyancy flux - in this loop th
        ! calculated at mid-points; later,  they will be averaged to int
        ! where they will ultimately be used.  At the surface, the coeff
        ! are taken from the lowest mid point.
          bfact    = g / ( t(i,k) * ( 1._r8 + zvir * qv(i,k) - ql(i,k) -
          chu(i,k) = ( 1._r8 + zvir * qt(i,k) ) * bfact / cpair
          chs(i,k) = ( ( 1._r8 + ( 1._r8 + zvir ) * gam(i,k) * cpair * t
          cmu(i,k) = zvir * bfact * t(i,k)
          cms(i,k) = latvap * chs(i,k)  -  bfact * t(i,k)
       end do
    end do

    do i = 1, ncol
       chu(i,pver+1) = chu(i,pver)
       chs(i,pver+1) = chs(i,pver)
       cmu(i,pver+1) = cmu(i,pver)
       cms(i,pver+1) = cms(i,pver)
    end do

    ! Compute slopes of conserved variables sl, qt within each layer k. 
    ! 'a' indicates the 'above' gradient from layer k-1 to layer k and 
    ! 'b' indicates the 'below' gradient from layer k   to layer k+1.
    ! We take a smaller (in absolute value)  of these gradients as the
    ! slope within layer k. If they have opposite signs,   gradient in 
    ! layer k is taken to be zero. I should re-consider whether   this
    ! profile reconstruction is the best or not.
    ! This is similar to the profile reconstruction used in the UWShCu. 

    do i = 1, ncol
     ! Slopes at endpoints determined by extrapolation
       slslope(i,pver) = ( sl(i,pver) - sl(i,pver-1) ) / ( pmid(i,pver) 
       qtslope(i,pver) = ( qt(i,pver) - qt(i,pver-1) ) / ( pmid(i,pver) 
       slslope(i,1)    = ( sl(i,2) - sl(i,1) ) / ( pmid(i,2) - pmid(i,1)
       qtslope(i,1)    = ( qt(i,2) - qt(i,1) ) / ( pmid(i,2) - pmid(i,1)
       dsldp_b(i)      = slslope(i,1)
       dqtdp_b(i)      = qtslope(i,1)
    end do

    do k = 2, pver - 1
       do i = 1, ncol
          dsldp_a    = dsldp_b(i)
          dqtdp_a    = dqtdp_b(i)
          dsldp_b(i) = ( sl(i,k+1) - sl(i,k) ) / ( pmid(i,k+1) - pmid(i,
          dqtdp_b(i) = ( qt(i,k+1) - qt(i,k) ) / ( pmid(i,k+1) - pmid(i,
          product    = dsldp_a * dsldp_b(i)
          if( product .le. 0._r8 ) then 
              slslope(i,k) = 0._r8
          else if( product .gt. 0._r8 .and. dsldp_a .lt. 0._r8 ) then 
              slslope(i,k) = max( dsldp_a, dsldp_b(i) )
          else if( product .gt. 0._r8 .and. dsldp_a .gt. 0._r8 ) then 
              slslope(i,k) = min( dsldp_a, dsldp_b(i) )
          end if
          product = dqtdp_a*dqtdp_b(i)
          if( product .le. 0._r8 ) then 
              qtslope(i,k) = 0._r8
          else if( product .gt. 0._r8 .and. dqtdp_a .lt. 0._r8 ) then 
              qtslope(i,k) = max( dqtdp_a, dqtdp_b(i) )
          else if( product .gt. 0._r8 .and. dqtdp_a .gt. 0._r8 ) then 
              qtslope(i,k) = min( dqtdp_a, dqtdp_b(i) )
          end if
       end do ! i
    end do ! k

    !  Compute saturation fraction at the interfacial layers for use in 
    !  flux computation.

    call sfdiag( pcols  , pver    , ncol    , qt      , ql      , sl    
                 pi     , pmid    , zi      , cld     , sfi     , sfuh  
                 sflh   , slslope , qtslope , qsat )

    ! Calculate buoyancy coefficients at all interfaces (1:pver+1) and (
    ! at all interfaces except surface. Note 'nbot_turb = pver', 'ntop_t
    ! With the previous definition of buoyancy coefficients at the surfa
    ! resulting buoyancy coefficients at the top and surface interfaces 
    ! identical to the buoyancy coefficients at the top and bottom layer
    ! that even though the dimension of (s2,n2,ri) is 'pver',  they are 
    ! at interfaces ( not at the layer mid-points ) except the surface. 

    do k = nbot_turb, ntop_turb + 1, -1
       km1 = k - 1
       do i = 1, ncol
          rdz      = 1._r8 / ( z(i,km1) - z(i,k) )
          dsldz    = ( sl(i,km1) - sl(i,k) ) * rdz
          dqtdz    = ( qt(i,km1) - qt(i,k) ) * rdz 
          chu(i,k) = ( chu(i,km1) + chu(i,k) ) * 0.5_r8
          chs(i,k) = ( chs(i,km1) + chs(i,k) ) * 0.5_r8
          cmu(i,k) = ( cmu(i,km1) + cmu(i,k) ) * 0.5_r8
          cms(i,k) = ( cms(i,km1) + cms(i,k) ) * 0.5_r8
          ch       = chu(i,k) * ( 1._r8 - sfi(i,k) ) + chs(i,k) * sfi(i,
          cm       = cmu(i,k) * ( 1._r8 - sfi(i,k) ) + cms(i,k) * sfi(i,
          n2(i,k)  = ch * dsldz +  cm * dqtdz
          s2(i,k)  = ( ( u(i,km1) - u(i,k) )**2 + ( v(i,km1) - v(i,k) )*
          s2(i,k)  = max( ntzero, s2(i,k) )
          ri(i,k)  = n2(i,k) / s2(i,k)
       end do
    end do 
    do i = 1, ncol
       n2(i,1) = n2(i,2)
       s2(i,1) = s2(i,2)
       ri(i,1) = ri(i,2)
    end do

  return

  end subroutine trbintd

  !=====================================================================
  !                                                                     
  !=====================================================================
  
  subroutine austausch_atm( pcols, pver, ncol, ri, s2, kvf )

    !-------------------------------------------------------------------
    !                                                                   
    ! Purpose: Computes exchange coefficients for free turbulent flows. 
    !          This is not used in the UW moist turbulence scheme.      
    !                                                                   
    ! Method:                                                           
    !                                                                   
    ! The free atmosphere diffusivities are based on standard mixing len
    ! forms for the neutral diffusivity multiplied by functns of Richard
    ! number. K = l^2 * |dV/dz| * f(Ri). The same functions are used for
    ! momentum, potential temperature, and constitutents.               
    !                                                                   
    ! The stable Richardson num function (Ri>0) is taken from Holtslag a
    ! Beljaars (1989), ECMWF proceedings. f = 1 / (1 + 10*Ri*(1 + 8*Ri))
    ! The unstable Richardson number function (Ri<0) is taken from  CCM1
    ! f = sqrt(1 - 18*Ri)                                               
    !                                                                   
    ! Author: B. Stevens (rewrite, August 2000)                         
    !                                                                   
    !-------------------------------------------------------------------
    implicit none
    
    ! --------------- ! 
    ! Input arguments !
    ! --------------- !

    integer,  intent(in)  :: pcols                ! Number of atmospheri
    integer,  intent(in)  :: pver                 ! Number of atmospheri
    integer,  intent(in)  :: ncol                 ! Number of atmospheri

    real(r8), intent(in)  :: s2(pcols,pver)       ! Shear squared
    real(r8), intent(in)  :: ri(pcols,pver)       ! Richardson no

    ! ---------------- !
    ! Output arguments !
    ! ---------------- !

    real(r8), intent(out) :: kvf(pcols,pver+1)    ! Eddy diffusivity for

    ! --------------- !
    ! Local Variables !
    ! --------------- !

    real(r8)              :: fofri                ! f(ri)
    real(r8)              :: kvn                  ! Neutral Kv

    integer               :: i                    ! Longitude index
    integer               :: k                    ! Vertical index

    ! ----------------------- !
    ! Main Computation Begins !
    ! ----------------------- !

    kvf(:ncol,:)           = 0.0_r8
    kvf(:ncol,pver+1)      = 0.0_r8
    kvf(:ncol,1:ntop_turb) = 0.0_r8

    ! Compute the free atmosphere vertical diffusion coefficients: kvh =

    do k = ntop_turb + 1, nbot_turb
       do i = 1, ncol
          if( ri(i,k) < 0.0_r8 ) then
              fofri = sqrt( max( 1._r8 - 18._r8 * ri(i,k), 0._r8 ) )
          else 
              fofri = 1.0_r8 / ( 1.0_r8 + 10.0_r8 * ri(i,k) * ( 1.0_r8 +
          end if
          kvn = ml2(k) * sqrt(s2(i,k))
          kvf(i,k) = max( zkmin, kvn * fofri )
       end do
    end do

    return

    end subroutine austausch_atm

    ! ------------------------------------------------------------------
    !                                                                   
    ! The University of Washington Moist Turbulence Scheme              
    !                                                                   
    ! Authors : Chris Bretherton at the University of Washington, Seattl
    !           Sungsu Park at the CGD/NCAR, Boulder, CO                
    !                                                                   
    ! ------------------------------------------------------------------

    subroutine caleddy( pcols        , pver         , ncol        ,     
                        sl           , qt           , ql          , slv 
                        v            , pi           , z           , zi  
                        qflx         , shflx        , slslope     , qtsl
                        chu          , chs          , cmu         , cms 
                        sflh         , n2           , s2          , ri  
                        pblh         , ustar        ,                   
                        kvh_in       , kvm_in       , kvh         , kvm 
                        tpert        , qpert        , qrlin       , kvf 
                        wstarent     , bprod        , sprod       , minp
                        tkes         , turbtype_f   , sm_aw       ,     
                        kbase_o      , ktop_o       , ncvfin_o    ,     
                        kbase_mg     , ktop_mg      , ncvfin_mg   ,     
                        kbase_f      , ktop_f       , ncvfin_f    ,     
                        wet_CL       , web_CL       , jtbu_CL     , jbbu
                        evhc_CL      , jt2slv_CL    , n2ht_CL     , n2hb
                        opt_depth_CL , radinvfrac_CL, radf_CL     , wsta
                        ebrk         , wbrk         , lbrk        , ricl
                        shcl         , smcl         ,                   
                        gh_a         , sh_a         , sm_a        , ri_a
                        wcap         , pblhp        , cld         , ipbl
                        wsedl        )

    !-------------------------------------------------------------------
    !                                                                   
    ! Purpose : This is a driver routine to compute eddy diffusion coeff
    !           for heat (sl), momentum (u, v), moisture (qt), and other
    !           constituents.   This scheme uses first order closure for
    !           turbulent layers (STL). For convective layers (CL), entr
    !           closure is used at the CL external interfaces, which is 
    !           to the diagnosis of a CL regime mean TKE from the instan
    !           thermodynamic and velocity profiles.   The CLs are diagn
    !           extending original CL layers of moist static instability
    !           adjacent weakly stably stratified interfaces,   stopping
    !           stability is too strong.   This allows a realistic depic
    !           dry convective boundary layers with a downgradient appro
    !                                                                   
    ! NOTE:     This routine currently assumes ntop_turb = 1, nbot_turb 
    !           ( turbulent diffusivities computed at all interior inter
    !           and will require modification to handle a different ntop
    !                                                                   
    ! Authors:  Sungsu Park and Chris Bretherton. 08/2006, 05/2008.     
    !                                                                   
    ! For details, see                                                  
    !                                                                   
    ! 1. 'A new moist turbulence parametrization in the Community Atmosp
    !     by Christopher S. Bretherton & Sungsu Park. J. Climate. 22. 34
    !                                                                   
    ! 2. 'The University of Washington shallow convection and moist turb
    !     and their impact on climate simulations with the Community Atm
    !     by Sungsu Park & Christopher S. Bretherton. J. Climate. 22. 34
    !                                                                   
    ! For questions on the scheme and code, send an email to            
    !     sungsup@ucar.edu or breth@washington.edu                      
    !                                                                   
    !-------------------------------------------------------------------

    ! ---------------- !
    ! Inputs variables !
    ! ---------------- !

    implicit none

    integer,  intent(in) :: pcols                     ! Number of atmosp
    integer,  intent(in) :: pver                      ! Number of atmosp
    integer,  intent(in) :: ncol                      ! Number of atmosp
    real(r8), intent(in) :: u(pcols,pver)             ! U wind [ m/s ]
    real(r8), intent(in) :: v(pcols,pver)             ! V wind [ m/s ]
    real(r8), intent(in) :: sl(pcols,pver)            ! Liquid water sta
    real(r8), intent(in) :: slv(pcols,pver)           ! Liquid water vir
    real(r8), intent(in) :: qt(pcols,pver)            ! Total speccific 
    real(r8), intent(in) :: ql(pcols,pver)            ! Liquid water spe
    real(r8), intent(in) :: pi(pcols,pver+1)          ! Interface pressu
    real(r8), intent(in) :: z(pcols,pver)             ! Layer midpoint h
    real(r8), intent(in) :: zi(pcols,pver+1)          ! Interface height
    real(r8), intent(in) :: chu(pcols,pver+1)         ! Buoyancy coeffi.
    real(r8), intent(in) :: chs(pcols,pver+1)         ! Buoyancy coeffi.
    real(r8), intent(in) :: cmu(pcols,pver+1)         ! Buoyancy coeffi.
    real(r8), intent(in) :: cms(pcols,pver+1)         ! Buoyancy coeffi.
    real(r8), intent(in) :: sfuh(pcols,pver)          ! Saturation fract
    real(r8), intent(in) :: sflh(pcols,pver)          ! Saturation fract
    real(r8), intent(in) :: n2(pcols,pver)            ! Interfacial (exc
    real(r8), intent(in) :: s2(pcols,pver)            ! Interfacial (exc
    real(r8), intent(in) :: ri(pcols,pver)            ! Interfacial (exc
    real(r8), intent(in) :: qflx(pcols)               ! Kinematic surfac
    real(r8), intent(in) :: shflx(pcols)              ! Kinematic surfac
    real(r8), intent(in) :: slslope(pcols,pver)       ! Slope of 'sl' in
    real(r8), intent(in) :: qtslope(pcols,pver)       ! Slope of 'qt' in
    real(r8), intent(in) :: qrlin(pcols,pver)         ! Input grid-mean 
    real(r8), intent(in) :: wsedl(pcols,pver)         ! Sedimentation ve
    real(r8), intent(in) :: ustar(pcols)              ! Surface friction
    real(r8), intent(in) :: rrho(pcols)               ! 1./bottom mid-po
    real(r8), intent(in) :: kvf(pcols,pver+1)         ! Free atmosphere 
    logical,  intent(in) :: wstarent                  ! Switch for choos
    real(r8), intent(in) :: minpblh(pcols)            ! Minimum PBL heig
    real(r8), intent(in) :: kvh_in(pcols,pver+1)      ! kvh saved from l
    real(r8), intent(in) :: kvm_in(pcols,pver+1)      ! kvm saved from l
    real(r8), intent(in) :: cld(pcols,pver)           ! Stratus Cloud Fr

    ! ---------------- !
    ! Output variables !
    ! ---------------- !

    real(r8), intent(out) :: kvh(pcols,pver+1)        ! Eddy diffusivity
    real(r8), intent(out) :: kvm(pcols,pver+1)        ! Eddy diffusivity
    real(r8), intent(out) :: pblh(pcols)              ! PBL top height [
    real(r8), intent(out) :: pblhp(pcols)             ! PBL top height p
    real(r8), intent(out) :: tpert(pcols)             ! Convective tempe
    real(r8), intent(out) :: qpert(pcols)             ! Convective humid
    real(r8), intent(out) :: wpert(pcols)             ! Turbulent veloci
    real(r8), intent(out) :: tke(pcols,pver+1)        ! Turbulent kineti
    real(r8), intent(out) :: bprod(pcols,pver+1)      ! Buoyancy product
    real(r8), intent(out) :: sprod(pcols,pver+1)      ! Shear production
    real(r8), intent(out) :: turbtype_f(pcols,pver+1) ! Turbulence type 
                                                      ! 0. = Non turbule
                                                      ! 1. = Stable turb
                                                      ! 2. = CL interior
                                                      ! 3. = Bottom exte
                                                      ! 4. = Top externa
                                                      ! 5. = Double entr
    real(r8), intent(out) :: sm_aw(pcols,pver+1)      ! Galperin instabi
    real(r8), intent(out) :: ipbl(pcols)              ! If 1, PBL is CL,
    real(r8), intent(out) :: kpblh(pcols)             ! Layer index cont

    ! --------------------------- !
    ! Diagnostic output variables !
    ! --------------------------- !

    real(r8) :: tkes(pcols)                           ! TKE at surface [
    real(r8) :: kbase_o(pcols,ncvmax)                 ! Original externa
    real(r8) :: ktop_o(pcols,ncvmax)                  ! Original externa
    real(r8) :: ncvfin_o(pcols)                       ! Original number 
    real(r8) :: kbase_mg(pcols,ncvmax)                ! kbase  just afte
    real(r8) :: ktop_mg(pcols,ncvmax)                 ! ktop   just afte
    real(r8) :: ncvfin_mg(pcols)                      ! ncvfin just afte
    real(r8) :: kbase_f(pcols,ncvmax)                 ! Final kbase  aft
    real(r8) :: ktop_f(pcols,ncvmax)                  ! Final ktop   aft
    real(r8) :: ncvfin_f(pcols)                       ! Final ncvfin aft
    real(r8) :: wet_CL(pcols,ncvmax)                  ! Entrainment rate
    real(r8) :: web_CL(pcols,ncvmax)                  ! Entrainment rate
    real(r8) :: jtbu_CL(pcols,ncvmax)                 ! Buoyancy jump ac
    real(r8) :: jbbu_CL(pcols,ncvmax)                 ! Buoyancy jump ac
    real(r8) :: evhc_CL(pcols,ncvmax)                 ! Evaporative enha
    real(r8) :: jt2slv_CL(pcols,ncvmax)               ! Jump of slv ( ac
    real(r8) :: n2ht_CL(pcols,ncvmax)                 ! n2 defined at th
    real(r8) :: n2hb_CL(pcols,ncvmax)                 ! n2 defined at th
    real(r8) :: lwp_CL(pcols,ncvmax)                  ! LWP in the CL to
    real(r8) :: opt_depth_CL(pcols,ncvmax)            ! Optical depth of
    real(r8) :: radinvfrac_CL(pcols,ncvmax)           ! Fraction of LW r
    real(r8) :: radf_CL(pcols,ncvmax)                 ! Buoyancy product
    real(r8) :: wstar_CL(pcols,ncvmax)                ! Convective veloc
    real(r8) :: wstar3fact_CL(pcols,ncvmax)           ! "wstar3fact" of 

    real(r8) :: gh_a(pcols,pver+1)                    ! Half of normaliz
    real(r8) :: sh_a(pcols,pver+1)                    ! Galperin instabi
    real(r8) :: sm_a(pcols,pver+1)                    ! Galperin instabi
    real(r8) :: ri_a(pcols,pver+1)                    ! Interfacial Rich

    real(r8) :: ebrk(pcols,ncvmax)                    ! Net CL mean TKE 
    real(r8) :: wbrk(pcols,ncvmax)                    ! Net CL mean norm
    real(r8) :: lbrk(pcols,ncvmax)                    ! Net energetic in
    real(r8) :: ricl(pcols,ncvmax)                    ! Mean Richardson 
    real(r8) :: ghcl(pcols,ncvmax)                    ! Half of normaliz
    real(r8) :: shcl(pcols,ncvmax)                    ! Instability func
    real(r8) :: smcl(pcols,ncvmax)                    ! Instability func

    real(r8) :: leng(pcols,pver+1)                    ! Turbulent length
    real(r8) :: wcap(pcols,pver+1)                    ! Normalized TKE [
                                                      ! the top/bottom e
    ! ------------------------ !
    ! Local Internal Variables !
    ! ------------------------ !

    logical :: belongcv(pcols,pver+1)                 ! True for interfa
    logical :: belongst(pcols,pver+1)                 ! True for stable 
    logical :: in_CL                                  ! True if interfac
    logical :: extend                                 ! True when CL is 
    logical :: extend_up                              ! True when CL is 
    logical :: extend_dn                              ! True when CL is 

    integer :: i                                      ! Longitude index
    integer :: k                                      ! Vertical index
    integer :: ks                                     ! Vertical index
    integer :: ncvfin(pcols)                          ! Total number of 
    integer :: ncvf                                   ! Total number of 
    integer :: ncv                                    ! Index of current
    integer :: ncvnew                                 ! Index of added S
    integer :: ncvsurf                                ! If nonzero, CL i
    integer :: kbase(pcols,ncvmax)                    ! Vertical index o
    integer :: ktop(pcols,ncvmax)                     ! Vertical index o
    integer :: kb, kt                                 ! kbase and ktop f
    integer :: ktblw                                  ! ktop of the CL l
    integer :: turbtype(pcols,pver+1)                 ! Interface turbul
                                                      ! 0 = Non turbulen
                                                      ! 1 = Stable turbu
                                                      ! 2 = CL interior 
                                                      ! 3 = Bottom exter
                                                      ! 4 = Top external
                                                      ! 5 = Double entra
    integer  :: ktopbl(pcols)                         ! PBL top height o
    real(r8) :: bflxs(pcols)                          ! Surface buoyancy
    real(r8) :: rcap                                  ! 'tke/ebrk' at al
    real(r8) :: jtzm                                  ! Interface layer 
    real(r8) :: jtsl                                  ! Jump of s_l acro
    real(r8) :: jtqt                                  ! Jump of q_t acro
    real(r8) :: jtbu                                  ! Jump of buoyancy
    real(r8) :: jtu                                   ! Jump of u across
    real(r8) :: jtv                                   ! Jump of v across
    real(r8) :: jt2slv                                ! Jump of slv ( ac
    real(r8) :: radf                                  ! Buoyancy product
    real(r8) :: jbzm                                  ! Interface layer 
    real(r8) :: jbsl                                  ! Jump of s_l acro
    real(r8) :: jbqt                                  ! Jump of q_t acro
    real(r8) :: jbbu                                  ! Jump of buoyancy
    real(r8) :: jbu                                   ! Jump of u across
    real(r8) :: jbv                                   ! Jump of v across
    real(r8) :: ch                                    ! Buoyancy coeffic
    real(r8) :: cm                                    ! sfuh(kt) and sfl
                                                      ! used for entrain
    real(r8) :: n2ht                                  ! n2 defined at th
    real(r8) :: n2hb                                  ! n2 defined at th
    real(r8) :: n2htSRCL                              ! n2 defined at th
                                                      ! n2htSRCL use SRC
    real(r8) :: gh                                    ! Half of normaliz
    real(r8) :: sh                                    ! Galperin instabi
    real(r8) :: sm                                    ! Galperin instabi
    real(r8) :: lbulk                                 ! Depth of turbule
    real(r8) :: dzht                                  ! Thickness of top
    real(r8) :: dzhb                                  ! Thickness of bot
    real(r8) :: rootp                                 ! Sqrt(net CL-mean
    real(r8) :: evhc                                  ! Evaporative enha
    real(r8) :: kentr                                 ! Effective entrai
    real(r8) :: lwp                                   ! Liquid water pat
    real(r8) :: opt_depth                             ! Optical depth of
    real(r8) :: radinvfrac                            ! Fraction of LW c
    real(r8) :: wet                                   ! CL top entrainme
    real(r8) :: web                                   ! CL bot entrainme
    real(r8) :: vyt                                   ! n2ht/n2 at the C
    real(r8) :: vyb                                   ! n2hb/n2 at the C
    real(r8) :: vut                                   ! Inverse Ri (=s2/
    real(r8) :: vub                                   ! Inverse Ri (=s2/
    real(r8) :: fact                                  ! Factor relating 
    real(r8) :: trma                                  ! Intermediate var
    real(r8) :: trmb                                  ! and cubic equati
    real(r8) :: trmc                                  !
    real(r8) :: trmp                                  !
    real(r8) :: trmq                                  !
    real(r8) :: qq                                    ! 
    real(r8) :: det                                   !
    real(r8) :: gg                                    ! Intermediate var
                                                      ! SRCL or SBCL bas
    real(r8) :: dzhb5                                 ! Half thickness o
    real(r8) :: dzht5                                 ! Half thickness o
    real(r8) :: qrlw(pcols,pver)                      ! Local grid-mean 

    real(r8) :: cldeff(pcols,pver)                    ! Effective stratu
    real(r8) :: qleff                                 ! Used for computi
    real(r8) :: tunlramp                              ! Ramping tunl
    real(r8) :: leng_imsi                             ! For Kv = max(Kv_
    real(r8) :: tke_imsi                              !
    real(r8) :: kvh_imsi                              !
    real(r8) :: kvm_imsi                              !
    real(r8) :: alph4exs                              ! For extended sta
    real(r8) :: ghmin                                 !   

    real(r8) :: sedfact                               ! For 'sedimentati

    ! Local variables specific for 'wstar' entrainment closure

    real(r8) :: cet                                   ! Proportionality 
    real(r8) :: ceb                                   ! Proportionality 
    real(r8) :: wstar                                 ! Convective veloc
    real(r8) :: wstar3                                ! Cubed convective
    real(r8) :: wstar3fact                            ! 1/(relative chan
    real(r8) :: rmin                                  ! sqrt(p)
    real(r8) :: fmin                                  ! f(rmin), where f
    real(r8) :: rcrit                                 ! ccrit*wstar
    real(r8) :: fcrit                                 ! f(rcrit)
    logical     noroot                                ! True if f(r) has

    !-----------------------!
    ! Start of Main Program !
    !-----------------------!
    
    ! Option: Turn-off LW radiative-turbulence interaction in PBL scheme
    !         by setting qrlw = 0.  Logical parameter 'set_qrlzero'  was
    !         defined in the first part of 'eddy_diff.F90' module. 

    if( set_qrlzero ) then
        qrlw(:,:) = 0._r8
    else
        qrlw(:ncol,:pver) = qrlin(:ncol,:pver)
    endif

    ! Define effective stratus fraction using the grid-mean ql.
    ! Modification : The contribution of ice should be carefully conside
    !                This should be done in combination with the 'qrlw' 
    !                overlapping assumption of liquid and ice stratus. 

    do k = 1, pver
       do i = 1, ncol
          if( choice_evhc .eq. 'ramp' .or. choice_radf .eq. 'ramp' ) the
              cldeff(i,k) = cld(i,k) * min( ql(i,k) / qmin, 1._r8 )
          else
              cldeff(i,k) = cld(i,k)
          endif
       end do
    end do

    ! For an extended stability function in the stable regime, re-define
    ! alph4exe and ghmin. This is for future work.

    if( ricrit .eq. 0.19_r8 ) then
        alph4exs = alph4
        ghmin    = -3.5334_r8
    elseif( ricrit .gt. 0.19_r8 ) then
        alph4exs = -2._r8 * b1 * alph2 / ( alph3 - 2._r8 * b1 * alph5 ) 
        ghmin    = -1.e10_r8
    else
        write(iulog,*) 'Error : ricrit should be larger than 0.19 in UW 
#ifdef WRF_PORT
        call wrf_message(iulog)
#endif 
        stop
    endif

    !
    ! Initialization of Diagnostic Output
    !

    do i = 1, ncol
       wet_CL(i,:ncvmax)        = 0._r8
       web_CL(i,:ncvmax)        = 0._r8
       jtbu_CL(i,:ncvmax)       = 0._r8
       jbbu_CL(i,:ncvmax)       = 0._r8
       evhc_CL(i,:ncvmax)       = 0._r8
       jt2slv_CL(i,:ncvmax)     = 0._r8
       n2ht_CL(i,:ncvmax)       = 0._r8
       n2hb_CL(i,:ncvmax)       = 0._r8                    
       lwp_CL(i,:ncvmax)        = 0._r8
       opt_depth_CL(i,:ncvmax)  = 0._r8
       radinvfrac_CL(i,:ncvmax) = 0._r8
       radf_CL(i,:ncvmax)       = 0._r8
       wstar_CL(i,:ncvmax)      = 0._r8          
       wstar3fact_CL(i,:ncvmax) = 0._r8
       ricl(i,:ncvmax)          = 0._r8
       ghcl(i,:ncvmax)          = 0._r8
       shcl(i,:ncvmax)          = 0._r8
       smcl(i,:ncvmax)          = 0._r8
       ebrk(i,:ncvmax)          = 0._r8
       wbrk(i,:ncvmax)          = 0._r8
       lbrk(i,:ncvmax)          = 0._r8
       gh_a(i,:pver+1)          = 0._r8
       sh_a(i,:pver+1)          = 0._r8
       sm_a(i,:pver+1)          = 0._r8
       ri_a(i,:pver+1)          = 0._r8
       sm_aw(i,:pver+1)         = 0._r8
       ipbl(i)                  = 0._r8
       kpblh(i)                 = real(pver,r8)
    end do  

    ! kvh and kvm are stored over timesteps in 'vertical_diffusion.F90' 
    ! passed in as kvh_in and kvm_in.  However,  at the first timestep t
    ! need to be computed and these are done just before calling 'caledd
    ! kvm and kvh are also stored over iterative time step in the first 
    ! of 'eddy_diff.F90'

    do k = 1, pver + 1
       do i = 1, ncol
        ! Initialize kvh and kvm to zero or kvf
          if( use_kvf ) then
              kvh(i,k) = kvf(i,k)
              kvm(i,k) = kvf(i,k)
          else
              kvh(i,k) = 0._r8
              kvm(i,k) = 0._r8
          end if
        ! Zero diagnostic quantities for the new diffusion step.
          wcap(i,k) = 0._r8
          leng(i,k) = 0._r8
          tke(i,k)  = 0._r8
          turbtype(i,k) = 0
       end do
    end do

    ! Initialize 'bprod' [ m2/s3 ] and 'sprod' [ m2/s3 ] at all interfac
    ! Note this initialization is a hybrid initialization since 'n2' [s-
    ! are calculated from the given current initial profile, while 'kvh_
    ! 'kvm_in' [m2/s] are from the previous iteration or previous time s
    ! This initially guessed 'bprod' and 'sprod' will be updated at the 
    ! 'caleddy' subroutine for diagnostic output.
    ! This computation of 'brpod,sprod' below is necessary for wstar-bas

    do k = 2, pver
       do i = 1, ncol
            bprod(i,k) = -kvh_in(i,k) * n2(i,k)
            sprod(i,k) =  kvm_in(i,k) * s2(i,k)
       end do
    end do

    ! Set 'bprod' and 'sprod' at top and bottom interface.
    ! In calculating 'surface' (actually lowest half-layer) buoyancy flu
    ! 'chu' at surface is defined to be the same as 'chu' at the mid-poi
    ! of lowest model layer (pver) at the end of 'trbind'. The same is f
    ! the other buoyancy coefficients.  'sprod(i,pver+1)'  is defined in
    ! consistent way as the definition of 'tkes' in the original code.
    ! ( Important Option ) If I want to isolate surface buoyancy flux fr
    ! the other parts of CL regimes energetically even though bflxs > 0,
    ! all I should do is to re-define 'bprod(i,pver+1)=0' in the below '
    ! block. Additionally for merging test of extending SBCL based on 'l
    ! in 'zisocl', I should use 'l2n2 = - wint / sh'  for similar treatm
    ! as previous code. All other parts of the code  are fully consisten
    ! treated by these change only.
    ! My future general convection scheme will use bflxs(i).

    do i = 1, ncol
       bprod(i,1) = 0._r8 ! Top interface
       sprod(i,1) = 0._r8 ! Top interface
       ch = chu(i,pver+1) * ( 1._r8 - sflh(i,pver) ) + chs(i,pver+1) * s
       cm = cmu(i,pver+1) * ( 1._r8 - sflh(i,pver) ) + cms(i,pver+1) * s
       bflxs(i) = ch * shflx(i) * rrho(i) + cm * qflx(i) * rrho(i)
       if( choice_tkes .eq. 'ibprod' ) then
           bprod(i,pver+1) = bflxs(i)
       else
           bprod(i,pver+1) = 0._r8
       endif
       sprod(i,pver+1) = (ustar(i)**3)/(vk*z(i,pver))
    end do

    ! Initially identify CL regimes in 'exacol'
    !    ktop  : Interface index of the CL top  external interface
    !    kbase : Interface index of the CL base external interface
    !    ncvfin: Number of total CLs
    ! Note that if surface buoyancy flux is positive ( bflxs = bprod(i,p
    ! surface interface is identified as an internal interface of CL. Ho
    ! though bflxs <= 0, if 'pver' interface is a CL internal interface 
    ! surface interface is identified as an external interface of CL. If
    ! and ri(pver) >= 0, then surface interface is identified as a stabl
    ! intereface (STL) as shown at the end of 'caleddy'. Even though a '
    ! passed into 'exacol', it is not used in the 'exacol'.

    call exacol( pcols, pver, ncol, ri, bflxs, minpblh, zi, ktop, kbase,

    ! Diagnostic output of CL interface indices before performing 'exten
    ! of CL regimes in 'zisocl'
    do i = 1, ncol
    do k = 1, ncvmax
       kbase_o(i,k) = real(kbase(i,k),r8)
       ktop_o(i,k)  = real(ktop(i,k),r8) 
       ncvfin_o(i)  = real(ncvfin(i),r8)
    end do
    end do 

    ! ----------------------------------- !
    ! Perform calculation for each column !
    ! ----------------------------------- !

    do i = 1, ncol

       ! Define Surface Interfacial Layer TKE, 'tkes'.
       ! In the current code, 'tkes' is used as representing TKE of surf
       ! layer (low half-layer of surface-based grid layer). In the code
       ! surface interfacial layer is assumed to be energetically  coupl
       ! parts of the CL regime based at the surface. In this sense, it 
       ! more reasonable to include both 'bprod' and 'sprod' in the defi
       ! Since 'tkes' cannot be negative, it is lower bounded by small p
       ! Note that inclusion of 'bprod' in the definition of 'tkes' may 
       ! and 'wstar3', and eventually, 'wet' at the CL top, especially w
       ! This might help to solve the problem of too shallow PBLH over t
       ! regime. If I want to exclude 'bprod(i,pver+1)' in calculating '
       ! bflxs > 0, all I should to do is to set 'bprod(i,pver+1) = 0' i
       ! initialization 'do' loop (explained above), NOT changing the fo
       ! tkes(i) in the below block. This is because for consistent trea
       ! other parts of the code also.
  
     ! tkes(i) = (b1*vk*z(i,pver)*sprod(i,pver+1))**(2._r8/3._r8)
       tkes(i) = max(b1*vk*z(i,pver)*(bprod(i,pver+1)+sprod(i,pver+1)), 
       tkes(i) = min(tkes(i), tkemax)
       tke(i,pver+1)  = tkes(i)
       wcap(i,pver+1) = tkes(i)/b1

       ! Extend and merge the initially identified CLs, relabel the CLs,
       ! CL internal mean energetics and stability functions in 'zisocl'
       ! The CL nearest to the surface is CL(1) and the CL index, ncv, i
       ! with height. The following outputs are from 'zisocl'. Here, the
       ! of below outputs are (pcols,ncvmax) (except the 'ncvfin(pcols)'
       ! 'belongcv(pcols,pver+1)) and 'ncv' goes from 1 to 'ncvfin'. 
       ! For 'ncv = ncvfin+1, ncvmax', below output are already initiali
       !      ncvfin       : Total number of CLs
       !      kbase(ncv)   : Base external interface index of CL
       !      ktop         : Top  external interface index of CL
       !      belongcv     : True if the interface (either internal or e
       !      ricl         : Mean Richardson number of internal CL
       !      ghcl         : Normalized buoyancy production '-l2n2/2e' [
       !      shcl         : Galperin instability function of heat-moist
       !      smcl         : Galperin instability function of momentum o
       !      lbrk, <l>int : Thickness of (energetically) internal CL (l
       !      wbrk, <W>int : Mean normalized TKE of internal CL  ([m2/s2
       !      ebrk, <e>int : Mean TKE of internal CL (b1*wbrk,[m2/s2])
       ! The ncvsurf is an identifier saying which CL regime is based at
       ! If 'ncvsurf=1', then the first CL regime is based at the surfac
       ! interface is not a part of CL (neither internal nor external), 
       ! After identifying and including SRCLs into the normal CL regime
       ! identified SRCLs are simply appended to the normal CL regimes u
       ! indices of 'ncvfin+1','ncvfin+2' (as will be shown in the below
       ! where 'ncvfin' is the final CL regime index produced after exte
       ! in 'zisocl' but before adding SRCLs), if any newly identified S
       ! 'ncvfin+1') is based at surface, then 'ncvsurf = ncvfin+1'. Thu
       ! be 0, 1, or >1. 'ncvsurf' can be a useful diagnostic output.   

       ncvsurf = 0
       if( ncvfin(i) .gt. 0 ) then 
           call zisocl( pcols  , pver     , i        ,           &
                        z      , zi       , n2       , s2      , & 
                        bprod  , sprod    , bflxs    , tkes    , &
                        ncvfin , kbase    , ktop     , belongcv, &
                        ricl   , ghcl     , shcl     , smcl    , & 
                        lbrk   , wbrk     , ebrk     ,           & 
                        extend , extend_up, extend_dn )
           if( kbase(i,1) .eq. pver + 1 ) ncvsurf = 1
       else
           belongcv(i,:) = .false.
       endif

       ! Diagnostic output after finishing extending-merging process in 
       ! Since we are adding SRCL additionally, we need to print out the

       do k = 1, ncvmax
          kbase_mg(i,k) = real(kbase(i,k))
          ktop_mg(i,k)  = real(ktop(i,k)) 
          ncvfin_mg(i)  = real(ncvfin(i))
       end do 

       ! ----------------------- !
       ! Identification of SRCLs !
       ! ----------------------- !

     ! Modification : This cannot identify the 'cirrus' layer due to the
     !                ql(i,k) .gt. qmin. This should be modified in futu
     !                a single thin cirrus layer.  
     !                Instead of ql, we may use cldn in future, includin
     !                contribution.

       ! ---------------------------------------------------------------
       ! Find single-layer radiatively-driven cloud-topped convective la
       ! SRCLs extend through a single model layer k, with entrainment a
       ! bottom interfaces, unless bottom interface is the surface.     
       ! The conditions for an SRCL is identified are:                  
       !                                                                
       !   1. Cloud in the layer, k : ql(i,k) .gt. qmin = 1.e-5 [ kg/kg 
       !   2. No cloud in the above layer (else assuming that some fract
       !      flux divergence in layer k is concentrated at just below t
       !      of layer k is invalid). Then, this condition might be sens
       !      vertical resolution of grid.                              
       !   3. LW radiative cooling (SW heating is assumed uniformly dist
       !      layer k, so not relevant to buoyancy production) in the la
       !      SW production might also contribute, which may be consider
       !   4. Internal stratification 'n2ht' of upper-half layer should 
       !      The 'n2ht' is pure internal stratification of upper half l
       !      using internal slopes of sl, qt in layer k (in contrast to
       !      interfacial slope) and saturation fraction in the upper-ha
       !      sfuh(k) (in contrast to sfi(k)).                          
       !   5. Top and bottom interfaces not both in the same existing co
       !      If SRCL is within the previouisly identified CL regimes, w
       !      a new SRCL.                                               
       !   6. k >= ntop_turb + 1 = 2                                    
       !   7. Ri at the top interface > ricrit = 0.19 (otherwise turbule
       !      broadly distribute the cloud top in the vertical, preventi
       !      radiative destabilization at the top interface).          
       !                                                                
       ! Note if 'k = pver', it identifies a surface-based single fog la
       ! warm advection fog. Note also the CL regime index of SRCLs itse
       ! with height similar to the regular CLs indices identified from 
       ! ---------------------------------------------------------------

       ncv  = 1
       ncvf = ncvfin(i)

       if( choice_SRCL .eq. 'remove' ) goto 222 

       do k = nbot_turb, ntop_turb + 1, -1 ! 'k = pver, 2, -1' is a laye

          if( ql(i,k) .gt. qmin .and. ql(i,k-1) .lt. qmin .and. qrlw(i,k
                                .and. ri(i,k) .ge. ricrit ) then

              ! In order to avoid any confliction with the treatment of 
              ! I need to impose an additional constraint that ambiguous
              ! SRCL. So, I added constraint that 'k+1' interface (base 
              ! layer) should not be a part of previously identified CL.
              ! is even true for external entrainment interfaces, below 
              ! fully sufficient.
 
              if( choice_SRCL .eq. 'nonamb' .and. belongcv(i,k+1) ) then
                  go to 220 
              endif

              ch = ( 1._r8 - sfuh(i,k) ) * chu(i,k) + sfuh(i,k) * chs(i,
              cm = ( 1._r8 - sfuh(i,k) ) * cmu(i,k) + sfuh(i,k) * cms(i,

              n2htSRCL = ch * slslope(i,k) + cm * qtslope(i,k)

              if( n2htSRCL .le. 0._r8 ) then

                  ! Test if bottom and top interfaces are part of the pr
                  ! If not, find appropriate index for the new SRCL. Not
                  ! calculation makes use of 'ncv set' obtained from 'zi
                  ! 'in_CL' is a parameter testing whether the new SRCL 
                  ! within the pre-existing CLs (.true.) or not (.false.

                  in_CL = .false.

                  do while ( ncv .le. ncvf )
                     if( ktop(i,ncv) .le. k ) then
                        if( kbase(i,ncv) .gt. k ) then 
                            in_CL = .true.
                        endif
                        exit             ! Exit from 'do while' loop if 
                     else
                        ncv = ncv + 1    ! Go up one CL
                     end if
                  end do ! ncv

                  if( .not. in_CL ) then ! SRCL is not within the pre-ex

                     ! Identify a new SRCL and add it to the pre-existin

                     ncvfin(i)       =  ncvfin(i) + 1
                     ncvnew          =  ncvfin(i)
                     ktop(i,ncvnew)  =  k
                     kbase(i,ncvnew) =  k+1
                     belongcv(i,k)   = .true.
                     belongcv(i,k+1) = .true.

                     ! Calculate internal energy of SRCL. There is no in
                     ! SRCL is elevated from the surface. Also, we simpl
                     ! stability function. Note that this assumption of 
                     ! does not influence numerical calculation- stabili
                     ! are just for diagnostic output. In general SRCLs 
                     ! based at surface with bflxs <= 0, there is no oth
                     ! neutral stability function.  However, in case of 
                     ! surface,  we can explicitly calculate non-zero st
                     ! in a consistent way.   Even though stability func
                     ! just diagnostic outputs not influencing numerical
                     ! would be informative to write out correct reasona
                     ! than simply assuming neutral stability. I am doin
                     ! Similar calculations were done for the SBCL and w
                     ! facial layer was merged by overlying CL in 'zisco

                     if( k .lt. pver ) then

                         wbrk(i,ncvnew) = 0._r8
                         ebrk(i,ncvnew) = 0._r8
                         lbrk(i,ncvnew) = 0._r8
                         ghcl(i,ncvnew) = 0._r8
                         shcl(i,ncvnew) = 0._r8
                         smcl(i,ncvnew) = 0._r8
                         ricl(i,ncvnew) = 0._r8

                     else ! Surface-based fog

                         if( bflxs(i) .gt. 0._r8 ) then    ! Incorporate
                                                           ! It is likel
                                                           ! if surface 
                                                           ! have been i
                             ebrk(i,ncvnew) = tkes(i)
                             lbrk(i,ncvnew) = z(i,pver)
                             wbrk(i,ncvnew) = tkes(i) / b1    
        
                             write(iulog,*) 'Major mistake in SRCL: bflx
#ifdef WRF_PORT
                             call wrf_message(iulog)
#endif 
                             write(iulog,*) 'bflxs = ', bflxs(i)
#ifdef WRF_PORT
                             call wrf_message(iulog)
#endif                              
                             write(iulog,*) 'ncvfin_o = ', ncvfin_o(i)
#ifdef WRF_PORT
                             call wrf_message(iulog)
#endif 
                             write(iulog,*) 'ncvfin_mg = ', ncvfin_mg(i)
#ifdef WRF_PORT
                             call wrf_message(iulog)
#endif 
                             do ks = 1, ncvmax
                                write(iulog,*) 'ncv =', ks, ' ', kbase_o
#ifdef WRF_PORT
                                call wrf_message(iulog)
#endif 
                             end do
                             stop

                         else                              ! Don't incor

                             ebrk(i,ncvnew) = 0._r8
                             lbrk(i,ncvnew) = 0._r8
                             wbrk(i,ncvnew) = 0._r8

                         endif

                         ! Calculate stability functions (ghcl, shcl, sm
                         ! using an reverse procedure starting from tkes
                         ! possible to calculate stability functions eve
                         ! Previous code just assumed neutral stability 
                         ! since alph5 = 0.7 > 0, alph3 = -35 < 0, the d
                         ! always positive if bflxs > 0. However, if bfl
                         ! can be zero. For this case, we provide a poss
                         ! value (the most stable state) to gh. Note als
                         ! positive value by a limiter. Also, sprod(i,pv
                         
                         gg = 0.5_r8 * vk * z(i,pver) * bprod(i,pver+1) 
                         if( abs(alph5-gg*alph3) .le. 1.e-7_r8 ) then
                           ! gh = -0.28_r8
                           ! gh = -3.5334_r8
                             gh = ghmin
                         else    
                             gh = gg / ( alph5 - gg * alph3 )
                         end if 
                       ! gh = min(max(gh,-0.28_r8),0.0233_r8)
                       ! gh = min(max(gh,-3.5334_r8),0.0233_r8)
                         gh = min(max(gh,ghmin),0.0233_r8)
                         ghcl(i,ncvnew) =  gh
                         shcl(i,ncvnew) =  max(0._r8,alph5/(1._r8+alph3*
                         smcl(i,ncvnew) =  max(0._r8,(alph1 + alph2*gh)/
                         ricl(i,ncvnew) = -(smcl(i,ncvnew)/shcl(i,ncvnew

                       ! 'ncvsurf' is CL regime index based at the surfa
                       ! such regime, then 'ncvsurf = 0'.
    
                         ncvsurf = ncvnew

                      end if

                  end if

              end if

          end if

   220 continue    

       end do ! End of 'k' loop where 'k' is a grid layer index running 

   222 continue

       ! ---------------------------------------------------------------
       ! Up to this point, we identified all kinds of CL regimes :      
       !   1. A SBCL. By construction, 'bflxs > 0' for SBCL.            
       !   2. Surface-based CL with multiple layers and 'bflxs =< 0'    
       !   3. Surface-based CL with multiple layers and 'bflxs > 0'     
       !   4. Regular elevated CL with two entraining interfaces        
       !   5. SRCLs. If SRCL is based at surface, it will be bflxs < 0. 
       ! '1-4' were identified from 'zisocl' while '5' were identified s
       ! after performing 'zisocl'. CL regime index of '1-4' increases w
       ! ( e.g., CL = 1 is the CL regime nearest to the surface ) while 
       ! index of SRCL is simply appended after the final index of CL re
       ! 'zisocl'. However, CL regime indices of SRCLs itself increases 
       ! when there are multiple SRCLs, similar to the regular CLs from 
       ! ---------------------------------------------------------------

       ! Diagnostic output of final CL regimes indices
       
       do k = 1, ncvmax
          kbase_f(i,k) = real(kbase(i,k))
          ktop_f(i,k)  = real(ktop(i,k)) 
          ncvfin_f(i)  = real(ncvfin(i))
       end do 

       ! ---------------------------------------- !
       ! Perform do loop for individual CL regime !
       ! ---------------------------------------- ! --------------------
       ! For individual CLs, compute                                    
       !   1. Entrainment rates at the CL top and (if any) base interfac
       !      appropriate entrainment closure (current code use 'wstar' 
       !   2. Net CL mean (i.e., including entrainment contribution) TKE
       !      and normalized TKE (wbrk).                                
       !   3. TKE (tke) and normalized TKE (wcap) profiles at all CL int
       !   4. ( kvm, kvh ) profiles at all CL interfaces.               
       !   5. ( bprod, sprod ) profiles at all CL interfaces.           
       ! Also calculate                                                 
       !   1. PBL height as the top external interface of surface-based 
       !   2. Characteristic excesses of convective 'updraft velocity (w
       !      'temperature (tpert)', and 'moisture (qpert)' in the surfa
       !      if any, for use in the separate convection scheme.        
       ! If there is no surface-based CL, 'PBL height' and 'convective e
       ! calculated later from surface-based STL (Stable Turbulent Layer
       ! ---------------------------------------------------------------

       ktblw = 0
       do ncv = 1, ncvfin(i)

          kt = ktop(i,ncv)
          kb = kbase(i,ncv)
          ! Check whether surface interface is energetically interior or
          if( kb .eq. (pver+1) .and. bflxs(i) .le. 0._r8 ) then
              lbulk = zi(i,kt) - z(i,pver)
          else
              lbulk = zi(i,kt) - zi(i,kb)
          end if

          ! Calculate 'turbulent length scale (leng)' and 'normalized TK
          ! at all CL interfaces except the surface.  Note that below 'w
          ! external interfaces are not correct. However, it does not in
          ! numerical calculation and correct normalized TKE at the entr
          ! interfaces will be re-calculated at the end of this 'do ncv'

          do k = min(kb,pver), kt, -1 
             if( choice_tunl .eq. 'rampcl' ) then
               ! In order to treat the case of 'ricl(i,ncv) >> 0' of sur
               ! with 'bflxs(i) < 0._r8', I changed ricl(i,ncv) -> min(0
               ! in the below exponential. This is necessary to prevent 
               ! by too large values (e.g., 700) of ricl(i,ncv)   
                 tunlramp = ctunl*tunl*(1._r8-(1._r8-1._r8/ctunl)*exp(mi
                 tunlramp = min(max(tunlramp,tunl),ctunl*tunl)
             elseif( choice_tunl .eq. 'rampsl' ) then
                 tunlramp = ctunl*tunl
               ! tunlramp = 0.765_r8
             else
                 tunlramp = tunl
             endif
             if( choice_leng .eq. 'origin' ) then
                 leng(i,k) = ( (vk*zi(i,k))**(-cleng) + (tunlramp*lbulk)
               ! leng(i,k) = vk*zi(i,k) / (1._r8+vk*zi(i,k)/(tunlramp*lb
             else
                 leng(i,k) = min( vk*zi(i,k), tunlramp*lbulk )          
             endif
             wcap(i,k) = (leng(i,k)**2) * (-shcl(i,ncv)*n2(i,k)+smcl(i,n
          end do ! k

          ! Calculate basic cross-interface variables ( jump condition )
          ! base external interface of CL.

          if( kb .lt. pver+1 ) then 

              jbzm = z(i,kb-1) - z(i,kb)                                
              jbsl = sl(i,kb-1) - sl(i,kb)                              
              jbqt = qt(i,kb-1) - qt(i,kb)                              
              jbbu = n2(i,kb) * jbzm                                    
              jbbu = max(jbbu,jbumin)                                   
              jbu  = u(i,kb-1) - u(i,kb)                                
              jbv  = v(i,kb-1) - v(i,kb)                                
              ch   = (1._r8 -sflh(i,kb-1))*chu(i,kb) + sflh(i,kb-1)*chs(
              cm   = (1._r8 -sflh(i,kb-1))*cmu(i,kb) + sflh(i,kb-1)*cms(
              n2hb = (ch*jbsl + cm*jbqt)/jbzm                           
              vyb  = n2hb*jbzm/jbbu                                     
              vub  = min(1._r8,(jbu**2+jbv**2)/(jbbu*jbzm) )            

          else 

            ! Below setting is necessary for consistent treatment when '
              jbbu = 0._r8
              n2hb = 0._r8
              vyb  = 0._r8
              vub  = 0._r8
              web  = 0._r8

          end if

          ! Calculate basic cross-interface variables ( jump condition )
          ! top external interface of CL. The meanings of variables are 
          ! the ones at the base interface.

          jtzm = z(i,kt-1) - z(i,kt)
          jtsl = sl(i,kt-1) - sl(i,kt)
          jtqt = qt(i,kt-1) - qt(i,kt)
          jtbu = n2(i,kt)*jtzm                                          
          jtbu = max(jtbu,jbumin)                                       
          jtu  = u(i,kt-1) - u(i,kt)
          jtv  = v(i,kt-1) - v(i,kt)
          ch   = (1._r8 -sfuh(i,kt))*chu(i,kt) + sfuh(i,kt)*chs(i,kt) 
          cm   = (1._r8 -sfuh(i,kt))*cmu(i,kt) + sfuh(i,kt)*cms(i,kt) 
          n2ht = (ch*jtsl + cm*jtqt)/jtzm                       
          vyt  = n2ht*jtzm/jtbu                                  
          vut  = min(1._r8,(jtu**2+jtv**2)/(jtbu*jtzm))             

          ! Evaporative enhancement factor of entrainment rate at the CL
          ! We take the full inversion strength to be 'jt2slv = slv(i,kt
          ! where 'kt-1' is in the ambiguous layer. However, for a cloud
          ! by another CL, it is possible that 'slv(i,kt-2) < slv(i,kt)'
          ! or excessive evhc, we lower-bound jt2slv and upper-bound evh
          ! used only for calculating 'evhc' : when calculating entrainm
          ! use normal interfacial buoyancy jump across CL top interface

          evhc   = 1._r8
          jt2slv = 0._r8

        ! Modification : I should check whether below 'jbumin' produces 
        !                In addition, our current formulation does not c

          if( choice_evhc .eq. 'orig' ) then

              if( ql(i,kt) .gt. qmin .and. ql(i,kt-1) .lt. qmin ) then 
                  jt2slv = slv(i,max(kt-2,1)) - slv(i,kt)
                  jt2slv = max( jt2slv, jbumin*slv(i,kt-1)/g )
                  evhc   = 1._r8 + a2l * a3l * latvap * ql(i,kt) / jt2sl
                  evhc   = min( evhc, evhcmax )
              end if

          elseif( choice_evhc .eq. 'ramp' ) then

              jt2slv = slv(i,max(kt-2,1)) - slv(i,kt)
              jt2slv = max( jt2slv, jbumin*slv(i,kt-1)/g )
              evhc   = 1._r8 + max(cldeff(i,kt)-cldeff(i,kt-1),0._r8) * 
              evhc   = min( evhc, evhcmax )

          elseif( choice_evhc .eq. 'maxi' ) then

              qleff  = max( ql(i,kt-1), ql(i,kt) ) 
              jt2slv = slv(i,max(kt-2,1)) - slv(i,kt)
              jt2slv = max( jt2slv, jbumin*slv(i,kt-1)/g )
              evhc   = 1._r8 + a2l * a3l * latvap * qleff / jt2slv
              evhc   = min( evhc, evhcmax )

          endif

          ! Calculate cloud-top radiative cooling contribution to buoyan
          ! Here,  'radf' [m2/s3] is additional buoyancy flux at the CL 
          ! associated with cloud-top LW cooling being mainly concentrat
          ! top interface ( just below CL top interface ).  Contribution
          ! within the cloud is not included in this radiative buoyancy 
          ! since SW heating is more broadly distributed throughout the 

          lwp        = 0._r8
          opt_depth  = 0._r8
          radinvfrac = 0._r8 
          radf       = 0._r8

          if( choice_radf .eq. 'orig' ) then

              if( ql(i,kt) .gt. qmin .and. ql(i,kt-1) .lt. qmin ) then 

                  lwp       = ql(i,kt) * ( pi(i,kt+1) - pi(i,kt) ) / g
                  opt_depth = 156._r8 * lwp  ! Estimated LW optical dept

                  ! Approximate LW cooling fraction concentrated at the 
                  ! polynomial approx to exact formula 1-2/opt_depth+2/(

                  radinvfrac  = opt_depth * ( 4._r8 + opt_depth ) / ( 6.
                  radf        = qrlw(i,kt) / ( pi(i,kt) - pi(i,kt+1) ) !
                  radf        = max( radinvfrac * radf * ( zi(i,kt) - zi
                ! We can disable cloud LW cooling contribution to turbul
                ! radf = 0._r8

              end if

          elseif( choice_radf .eq. 'ramp' ) then

                  lwp         = ql(i,kt) * ( pi(i,kt+1) - pi(i,kt) ) / g
                  opt_depth   = 156._r8 * lwp  ! Estimated LW optical de
                  radinvfrac  = opt_depth * ( 4._r8 + opt_depth ) / ( 6.
                  radinvfrac  = max(cldeff(i,kt)-cldeff(i,kt-1),0._r8) *
                  radf        = qrlw(i,kt) / ( pi(i,kt) - pi(i,kt+1) ) !
                  radf        = max( radinvfrac * radf * ( zi(i,kt) - zi

          elseif( choice_radf .eq. 'maxi' ) then

                ! Radiative flux divergence both in 'kt' and 'kt-1' laye
                ! 1. From 'kt' layer
                  lwp         = ql(i,kt) * ( pi(i,kt+1) - pi(i,kt) ) / g
                  opt_depth   = 156._r8 * lwp  ! Estimated LW optical de
                  radinvfrac  = opt_depth * ( 4._r8 + opt_depth ) / ( 6.
                  radf        = max( radinvfrac * qrlw(i,kt) / ( pi(i,kt
                ! 2. From 'kt-1' layer and add the contribution from 'kt
                  lwp         = ql(i,kt-1) * ( pi(i,kt) - pi(i,kt-1) ) /
                  opt_depth   = 156._r8 * lwp  ! Estimated LW optical de
                  radinvfrac  = opt_depth * ( 4._r8 + opt_depth ) / ( 6.
                  radf        = radf + max( radinvfrac * qrlw(i,kt-1) / 
                                            0._r8 )
                  radf        = max( radf, 0._r8 ) * chs(i,kt) 

          endif

          ! ------------------------------------------------------------
          ! Calculate 'wstar3' by summing buoyancy productions within CL
          !   1. Interior buoyancy production ( bprod: fcn of TKE )     
          !   2. Cloud-top radiative cooling                            
          !   3. Surface buoyancy flux contribution only when bflxs > 0.
          !      Note that master length scale, lbulk, has already been 
          !      corrctly defined at the first part of this 'do ncv' loo
          !      considering the sign of bflxs.                         
          ! This 'wstar3' is used for calculation of entrainment rate.  
          ! Note that this 'wstar3' formula does not include shear produ
          ! and the effect of drizzle, which should be included later.  
          ! Q : Strictly speaking, in calculating interior buoyancy prod
          !     the use of 'bprod' is not correct, since 'bprod' is not 
          !     value but initially guessed value.   More reasonably, we
          !     use '-leng(i,k)*sqrt(b1*wcap(i,k))*shcl(i,ncv)*n2(i,k)' 
          !     of 'bprod(i,k)', although this is still an  approximatio
          !     tke(i,k) is not exactly 'b1*wcap(i,k)'  due to a transpo
          !     However since iterative calculation will be performed af
          !     below might also be OK. But I should test this alternati
          ! ------------------------------------------------------------

          dzht   = zi(i,kt)  - z(i,kt)     ! Thickness of CL top half-la
          dzhb   = z(i,kb-1) - zi(i,kb)    ! Thickness of CL bot half-la
          wstar3 = radf * dzht
          do k = kt + 1, kb - 1 ! If 'kt = kb - 1', this loop will not b
               wstar3 =  wstar3 + bprod(i,k) * ( z(i,k-1) - z(i,k) )
             ! Below is an alternative which may speed up convergence.
             ! However, for interfaces merged into original CL, it can
             ! be 'wcap(i,k)<0' since 'n2(i,k)>0'.  Thus, I should use
             ! the above original one.
             ! wstar3 =  wstar3 - leng(i,k)*sqrt(b1*wcap(i,k))*shcl(i,nc
             !                    (z(i,k-1) - z(i,k))
          end do      
          if( kb .eq. (pver+1) .and. bflxs(i) .gt. 0._r8 ) then
             wstar3 = wstar3 + bflxs(i) * dzhb
           ! wstar3 = wstar3 + bprod(i,pver+1) * dzhb
          end if   
          wstar3 = max( 2.5_r8 * wstar3, 0._r8 )
   
          ! ------------------------------------------------------------
          ! Below single block is for 'sedimentation-entrainment feedbac
          ! ------------------------------------------------------------

          if( id_sedfact ) then
            ! wsed    = 7.8e5_r8*(ql(i,kt)/ncliq(i,kt))**(2._r8/3._r8)
              sedfact = exp(-ased*wsedl(i,kt)/(wstar3**(1._r8/3._r8)+1.e
              if( choice_evhc .eq. 'orig' ) then
                  if (ql(i,kt).gt.qmin .and. ql(i,kt-1).lt.qmin) then
                      jt2slv = slv(i,max(kt-2,1)) - slv(i,kt)
                      jt2slv = max(jt2slv, jbumin*slv(i,kt-1)/g)
                      evhc = 1._r8+sedfact*a2l*a3l*latvap*ql(i,kt) / jt2
                      evhc = min(evhc,evhcmax)
                  end if
              elseif( choice_evhc .eq. 'ramp' ) then
                  jt2slv = slv(i,max(kt-2,1)) - slv(i,kt)
                  jt2slv = max(jt2slv, jbumin*slv(i,kt-1)/g)
                  evhc = 1._r8+max(cldeff(i,kt)-cldeff(i,kt-1),0._r8)*se
                  evhc = min(evhc,evhcmax)
              elseif( choice_evhc .eq. 'maxi' ) then
                  qleff  = max(ql(i,kt-1),ql(i,kt))
                  jt2slv = slv(i,max(kt-2,1)) - slv(i,kt)
                  jt2slv = max(jt2slv, jbumin*slv(i,kt-1)/g)
                  evhc = 1._r8+sedfact*a2l*a3l*latvap*qleff / jt2slv
                  evhc = min(evhc,evhcmax)
              endif
          endif

          ! ------------------------------------------------------------
          ! Now diagnose CL top and bottom entrainment rates (and the co
          ! top/bottom entrainments to wstar3) using entrainment closure
          !                                                             
          !                   wet = cet*wstar3, web = ceb*wstar3        
          !                                                             
          ! where cet and ceb depend on the entrainment interface jumps,
          ! No entrainment is diagnosed unless the wstar3 > 0. Note '1/w
          ! a factor indicating the enhancement of wstar3 due to entrain
          ! Q : Below setting of 'wstar3fact = max(..,0.5)'might prevent
          !     case when buoyancy consumption by entrainment is  strong
          !     top radiative cooling production. Is that OK ? No.  Acco
          !     modeling study, entrainment buoyancy consumption was alw
          !     fraction of other net productions, rather than a separat
          !     below max limit of wstar3fact is correct.   'wstar3fact 
          !     prevents unreasonable enhancement of CL entrainment rate
          !     entrainment instability, CTEI.                          
          ! Q : Use of the same dry entrainment coefficient, 'a1i' both 
          !     and base interfaces may result in too small 'wstar3' and
          !     as was seen in my generalized bulk modeling study. This 
          !     considered later                                        
          ! ------------------------------------------------------------
          
          if( wstar3 .gt. 0._r8 ) then
              cet = a1i * evhc / ( jtbu * lbulk )
              if( kb .eq. pver + 1 ) then 
                  wstar3fact = max( 1._r8 + 2.5_r8 * cet * n2ht * jtzm *
              else    
                  ceb = a1i / ( jbbu * lbulk )
                  wstar3fact = max( 1._r8 + 2.5_r8 * cet * n2ht * jtzm *
                                          + 2.5_r8 * ceb * n2hb * jbzm *
              end if
              wstar3 = wstar3 / wstar3fact       
          else ! wstar3 == 0
              wstar3fact = 0._r8 ! This is just for dianostic output
              cet        = 0._r8
              ceb        = 0._r8
          end if 

          ! ------------------------------------------------------------
          ! Calculate net CL mean TKE including entrainment contribution
          ! canonical cubic equation. The solution of cubic equ. is 'roo
          ! where 'ebrk' originally (before solving cubic eq.) was inter
          ! but after solving cubic equation,  it is replaced by net CL 
          ! same variable 'ebrk'.                                       
          ! ------------------------------------------------------------
          ! Solve cubic equation (canonical form for analytic solution) 
          !   r^3 - 3*trmp*r - 2*trmq = 0,   r = sqrt<e>                
          ! to estimate <e> for CL, derived from layer-mean TKE balance:
          !                                                             
          !   <e>^(3/2)/(b_1*<l>) \approx <B + S>   (*)                 
          !   <B+S> = (<B+S>_int * l_int + <B+S>_et * dzt + <B+S>_eb * d
          !   <B+S>_int = <e>^(1/2)/(b_1*<l>)*<e>_int                   
          !   <B+S>_et  = (-vyt+vut)*wet*jtbu + radf                    
          !   <B+S>_eb  = (-vyb+vub)*web*jbbu                           
          !                                                             
          ! where:                                                      
          !   <> denotes a vertical avg (over the whole CL unless indica
          !   l_int (called lbrk below) is aggregate thickness of interi
          !   dzt = zi(i,kt)-z(i,kt)   is thickness of top entrainment l
          !   dzb = z(i,kb-1)-zi(i,kb) is thickness of bot entrainment l
          !   <e>_int (called ebrk below) is the CL-mean TKE if only int
          !                               interfaces contributed.       
          !   wet, web                  are top. bottom entrainment rate
          !                                                             
          ! For a single-level radiatively-driven convective layer, ther
          ! interior interfaces so 'ebrk' = 'lbrk' = 0. If the CL goes t
          ! surface, 'vyb' and 'vub' are set to zero before and 'ebrk' a
          ! have already incorporated the surface interfacial layer cont
          ! so the same formulas still apply.                           
          !                                                             
          ! In the original formulation based on TKE,                   
          !    wet*jtbu = a1l*evhc*<e>^3/2/leng(i,kt)                   
          !    web*jbbu = a1l*<e>^3/2/leng(i,kt)                        
          !                                                             
          ! In the wstar formulation                                    
          !    wet*jtbu = a1i*evhc*wstar3/lbulk                         
          !    web*jbbu = a1i*wstar3/lbulk,                             
          ! ------------------------------------------------------------

          fact = ( evhc * ( -vyt + vut ) * dzht + ( -vyb + vub ) * dzhb 

          if( wstarent ) then

              ! (Option 1) 'wstar' entrainment formulation 
              ! Here trmq can have either sign, and will usually be nonz
              ! cloud topped CLs.  If trmq > 0, there will be two positi
              ! the larger one. Why ? If necessary, we limit entrainment
              ! a solution with r < ccrit*wstar ( Why ? ) where we take 

              trma = 1._r8          
              trmp = ebrk(i,ncv) * ( lbrk(i,ncv) / lbulk ) / 3._r8 + ntz
              trmq = 0.5_r8 * b1 * ( leng(i,kt)  / lbulk ) * ( radf * dz

              ! Check if there is an acceptable root with r > rcrit = cc
              ! To do this, first find local minimum fmin of the cubic f
              ! and value fcrit = f(rcrit).

              rmin  = sqrt(trmp)
              fmin  = rmin * ( rmin * rmin - 3._r8 * trmp ) - 2._r8 * tr
              wstar = wstar3**onet
              rcrit = ccrit * wstar
              fcrit = rcrit * ( rcrit * rcrit - 3._r8 * trmp ) - 2._r8 *

              ! No acceptable root exists (noroot = .true.) if either:
              !    1) rmin < rcrit (in which case cubic is monotone incr
              !       and f(rcrit) > 0.
              ! or 2) rmin > rcrit (in which case min of f(r) in r > rcr
              !       and f(rmin) > 0.  
              ! In this case, we reduce entrainment and wstar3 such that
              ! this changes the coefficients of the cubic.   It might b
              ! check when and how many 'noroot' cases occur,  since whe
              ! will impose arbitrary limit on 'wstar3, wet, web, and eb

              noroot = ( ( rmin .lt. rcrit ) .and. ( fcrit .gt. 0._r8 ) 
                  .or. ( ( rmin .ge. rcrit ) .and. ( fmin  .gt. 0._r8 ) 
              if( noroot ) then ! Solve cubic for r
                  trma = 1._r8 - b1 * ( leng(i,kt) / lbulk ) * a1i * fac
                  trma = max( trma, 0.5_r8 )  ! Limit entrainment enhanc
                  trmp = trmp / trma 
                  trmq = 0.5_r8 * b1 * ( leng(i,kt) / lbulk ) * radf * d
              end if   ! noroot

              ! Solve the cubic equation

              qq = trmq**2 - trmp**3
              if( qq .ge. 0._r8 ) then 
                  rootp = ( trmq + sqrt(qq) )**(1._r8/3._r8) + ( max( tr
              else
                  rootp = 2._r8 * sqrt(trmp) * cos( acos( trmq / sqrt(tr
              end if
 
              ! Adjust 'wstar3' only if there is 'noroot'. 
              ! And calculate entrainment rates at the top and base inte

              if( noroot )  wstar3 = ( rootp / ccrit )**3     ! Adjust w
              wet = cet * wstar3                              ! Find ent
              if( kb .lt. pver + 1 ) web = ceb * wstar3       ! When 'kb

          else !

              ! (Option.2) wstarentr = .false. Use original entrainment 
              ! trmp > 0 if there are interior interfaces in CL, trmp = 
              ! trmq > 0 if there is cloudtop radiative cooling, trmq = 
             
              trma = 1._r8 - b1 * a1l * fact
              trma = max( trma, 0.5_r8 )  ! Prevents runaway entrainment
              trmp = ebrk(i,ncv) * ( lbrk(i,ncv) / lbulk ) / ( 3._r8 * t
              trmq = 0.5_r8 * b1 * ( leng(i,kt)  / lbulk ) * radf * dzht

              qq = trmq**2 - trmp**3
              if( qq .ge. 0._r8 ) then 
                  rootp = ( trmq + sqrt(qq) )**(1._r8/3._r8) + ( max( tr
              else ! Also part of case 3
                  rootp = 2._r8 * sqrt(trmp) * cos( acos( trmq / sqrt(tr
              end if   ! qq

             ! Find entrainment rates and limit them by free-entrainment

              wet = a1l * rootp * min( evhc * rootp**2 / ( leng(i,kt) * 
              if( kb .lt. pver + 1 ) web = a1l * rootp * min( evhc * roo

          end if ! wstarentr

          ! ---------------------------------------------------- !
          ! Finally, get the net CL mean TKE and normalized TKE  ! 
          ! ---------------------------------------------------- !

          ebrk(i,ncv) = rootp**2
          ebrk(i,ncv) = min(ebrk(i,ncv),tkemax) ! Limit CL-avg TKE used 
          wbrk(i,ncv) = ebrk(i,ncv)/b1  
        
          ! The only way ebrk = 0 is for SRCL which are actually radiati
          ! at top interface. In this case, we remove 'convective' label
          ! interfaces around this layer. This case should now be imposs
          ! we flag it. Q: I can't understand why this case is impossibl
          ! due to various limiting procedures used in solving cubic equ
          ! In case of SRCL, 'ebrk' should be positive due to cloud top 
          ! cooling contribution, although 'ebrk(internal)' of SRCL befo
          ! entrainment contribution (which include LW cooling contribut
          ! zero. 

          if( ebrk(i,ncv) .le. 0._r8 ) then
              write(iulog,*) 'CALEDDY: Warning, CL with zero TKE, i, kt,
#ifdef WRF_PORT
              call wrf_message(iulog)
#endif               
              belongcv(i,kt) = .false.
              belongcv(i,kb) = .false. 
          end if
          
          ! ------------------------------------------------------------
          ! Calculate complete TKE profiles at all CL interfaces, capped
          ! We approximate TKE = <e> at entrainment interfaces. However 
          ! based at surface, correct 'tkes' will be inserted to tke(i,p
          ! Note that this approximation at CL external interfaces do no
          ! numerical calculation since 'e' at external interfaces are n
          ! actual numerical calculation afterward. In addition in order
          ! correct TKE averaged over the PBL in the cumulus scheme,it i
          ! to set e = <e> at the top entrainment interface.  Since net 
          ! 'ebrk' obtained by solving cubic equation already includes t
          ! is included when bflxs > 0 but not when bflxs <= 0 into inte
          ! 'tkes' should be written to tke(i,pver+1)                   
          ! ------------------------------------------------------------

          ! 1. At internal interfaces          
          do k = kb - 1, kt + 1, -1
             rcap = ( b1 * ae + wcap(i,k) / wbrk(i,ncv) ) / ( b1 * ae + 
             rcap = min( max(rcap,rcapmin), rcapmax )
             tke(i,k) = ebrk(i,ncv) * rcap
             tke(i,k) = min( tke(i,k), tkemax )
             kvh(i,k) = leng(i,k) * sqrt(tke(i,k)) * shcl(i,ncv)
             kvm(i,k) = leng(i,k) * sqrt(tke(i,k)) * smcl(i,ncv)
             bprod(i,k) = -kvh(i,k) * n2(i,k)
             sprod(i,k) =  kvm(i,k) * s2(i,k)
             turbtype(i,k) = 2                     ! CL interior interfa
             sm_aw(i,k) = smcl(i,ncv)/alph1        ! Diagnostic output f
          end do

          ! 2. At CL top entrainment interface
          kentr = wet * jtzm
          kvh(i,kt) = kentr
          kvm(i,kt) = kentr
          bprod(i,kt) = -kentr * n2ht + radf       ! I must use 'n2ht' n
          sprod(i,kt) =  kentr * s2(i,kt)
          turbtype(i,kt) = 4                       ! CL top entrainment 
          trmp = -b1 * ae / ( 1._r8 + b1 * ae )
          trmq = -(bprod(i,kt)+sprod(i,kt))*b1*leng(i,kt)/(1._r8+b1*ae)/
          rcap = compute_cubic(0._r8,trmp,trmq)**2._r8
          rcap = min( max(rcap,rcapmin), rcapmax )
          tke(i,kt)  = ebrk(i,ncv) * rcap
          tke(i,kt)  = min( tke(i,kt), tkemax )
          sm_aw(i,kt) = smcl(i,ncv) / alph1        ! Diagnostic output f

          ! 3. At CL base entrainment interface and double entraining in
          ! When current CL base is also the top interface of CL regime 
          ! simply add the two contributions for calculating eddy diffus
          ! and buoyancy/shear production. Below code correctly works be
          ! we (CL regime index) always go from surface upward.

          if( kb .lt. pver + 1 ) then 

              kentr = web * jbzm

              if( kb .ne. ktblw ) then

                  kvh(i,kb) = kentr
                  kvm(i,kb) = kentr
                  bprod(i,kb) = -kvh(i,kb)*n2hb     ! I must use 'n2hb' 
                  sprod(i,kb) =  kvm(i,kb)*s2(i,kb)
                  turbtype(i,kb) = 3                ! CL base entrainmen
                  trmp = -b1*ae/(1._r8+b1*ae)
                  trmq = -(bprod(i,kb)+sprod(i,kb))*b1*leng(i,kb)/(1._r8
                  rcap = compute_cubic(0._r8,trmp,trmq)**2._r8
                  rcap = min( max(rcap,rcapmin), rcapmax )
                  tke(i,kb)  = ebrk(i,ncv) * rcap
                  tke(i,kb)  = min( tke(i,kb),tkemax )

              else
                  
                  kvh(i,kb) = kvh(i,kb) + kentr 
                  kvm(i,kb) = kvm(i,kb) + kentr
                ! dzhb5 : Half thickness of the lowest  layer of  curren
                ! dzht5 : Half thickness of the highest layer of adjacen
                  dzhb5 = z(i,kb-1) - zi(i,kb)
                  dzht5 = zi(i,kb) - z(i,kb)
                  bprod(i,kb) = ( dzht5*bprod(i,kb) - dzhb5*kentr*n2hb )
                  sprod(i,kb) = ( dzht5*sprod(i,kb) + dzhb5*kentr*s2(i,k
                  trmp = -b1*ae/(1._r8+b1*ae)
                  trmq = -kentr*(s2(i,kb)-n2hb)*b1*leng(i,kb)/(1._r8+b1*
                  rcap = compute_cubic(0._r8,trmp,trmq)**2._r8
                  rcap = min( max(rcap,rcapmin), rcapmax )
                  tke_imsi = ebrk(i,ncv) * rcap
                  tke_imsi = min( tke_imsi, tkemax )
                  tke(i,kb)  = ( dzht5*tke(i,kb) + dzhb5*tke_imsi ) / ( 
                  tke(i,kb)  = min(tke(i,kb),tkemax)
                  turbtype(i,kb) = 5                ! CL double entraini
                 
              end if

           else

             ! If CL base interface is surface, compute similarly using 
             ! Even when bflx < 0, use the same formula in order to impo
             ! tke(i,kb) at bflx = 0._r8
 
             rcap = (b1*ae + wcap(i,kb)/wbrk(i,ncv))/(b1*ae + 1._r8)
             rcap = min( max(rcap,rcapmin), rcapmax )
             tke(i,kb) = ebrk(i,ncv) * rcap
             tke(i,kb) = min( tke(i,kb),tkemax )

          end if

          ! For double entraining interface, simply use smcl(i,ncv) of t
          ! Below 'sm_aw' is a diagnostic output for use in the microphy
          ! When 'kb' is surface, 'sm' will be over-written later below.

          sm_aw(i,kb) = smcl(i,ncv)/alph1             

          ! Calculate wcap at all interfaces of CL. Put a  minimum thres
          ! to prevent possible division by zero.  'wcap' at CL internal
          ! are already calculated in the first part of 'do ncv' loop co
          ! When 'kb.eq.pver+1', below formula produces the identical re
          ! 'tkes(i)/b1' if leng(i,kb) is set to vk*z(i,pver). Note  wca
          ! is already defined as 'tkes(i)/b1' at the first part of cale
          
          wcap(i,kt) = (bprod(i,kt)+sprod(i,kt))*leng(i,kt)/sqrt(max(tke
          if( kb .lt. pver + 1 ) then
              wcap(i,kb) = (bprod(i,kb)+sprod(i,kb))*leng(i,kb)/sqrt(max
          end if

          ! Save the index of upper external interface of current CL-reg
          ! handle the case when this interface is also the lower extern
          ! CL-regime located just above. 

          ktblw = kt 

          ! Diagnostic Output

          wet_CL(i,ncv)        = wet
          web_CL(i,ncv)        = web
          jtbu_CL(i,ncv)       = jtbu
          jbbu_CL(i,ncv)       = jbbu
          evhc_CL(i,ncv)       = evhc
          jt2slv_CL(i,ncv)     = jt2slv
          n2ht_CL(i,ncv)       = n2ht
          n2hb_CL(i,ncv)       = n2hb          
          lwp_CL(i,ncv)        = lwp
          opt_depth_CL(i,ncv)  = opt_depth
          radinvfrac_CL(i,ncv) = radinvfrac
          radf_CL(i,ncv)       = radf
          wstar_CL(i,ncv)      = wstar          
          wstar3fact_CL(i,ncv) = wstar3fact          

       end do        ! ncv
 
       ! Calculate PBL height and characteristic cumulus excess for use 
       ! cumulus convection shceme. Also define turbulence type at the s
       ! when the lowest CL is based at the surface. These are just diag
       ! outputs, not influencing numerical calculation of current PBL s
       ! If the lowest CL is based at the surface, define the PBL depth 
       ! CL top interface. The same rule is applied for all CLs includin

       if( ncvsurf .gt. 0 ) then

           ktopbl(i) = ktop(i,ncvsurf)
           pblh(i)   = zi(i, ktopbl(i))
           pblhp(i)  = pi(i, ktopbl(i))
           wpert(i)  = max(wfac*sqrt(ebrk(i,ncvsurf)),wpertmin)
           tpert(i)  = max(abs(shflx(i)*rrho(i)/cpair)*tfac/wpert(i),0._
           qpert(i)  = max(abs(qflx(i)*rrho(i))*tfac/wpert(i),0._r8)

           if( bflxs(i) .gt. 0._r8 ) then
               turbtype(i,pver+1) = 2 ! CL interior interface
           else
               turbtype(i,pver+1) = 3 ! CL external base interface
           endif

           ipbl(i)  = 1._r8
           kpblh(i) = ktopbl(i) - 1._r8

       end if ! End of the calculationf of te properties of surface-base

       ! -------------------------------------------- !
       ! Treatment of Stable Turbulent Regime ( STL ) !
       ! -------------------------------------------- !

       ! Identify top and bottom most (internal) interfaces of STL excep
       ! Also, calculate 'turbulent length scale (leng)' at each STL int

       belongst(i,1) = .false.   ! k = 1 (top interface) is assumed non-
       do k = 2, pver            ! k is an interface index
          belongst(i,k) = ( ri(i,k) .lt. ricrit ) .and. ( .not. belongcv
          if( belongst(i,k) .and. ( .not. belongst(i,k-1) ) ) then
              kt = k             ! Top interface index of STL
          elseif( .not. belongst(i,k) .and. belongst(i,k-1) ) then
              kb = k - 1         ! Base interface index of STL
              lbulk = z(i,kt-1) - z(i,kb)
              do ks = kt, kb
                 if( choice_tunl .eq. 'rampcl' ) then
                     tunlramp = tunl
                 elseif( choice_tunl .eq. 'rampsl' ) then
                    tunlramp = max( 1.e-3_r8, ctunl * tunl * exp(-log(ct
                  ! tunlramp = 0.065_r8 + 0.7_r8 * exp(-20._r8*ri(i,ks))
                 else
                    tunlramp = tunl
                 endif
                 if( choice_leng .eq. 'origin' ) then
                     leng(i,ks) = ( (vk*zi(i,ks))**(-cleng) + (tunlramp*
                   ! leng(i,ks) = vk*zi(i,ks) / (1._r8+vk*zi(i,ks)/(tunl
                 else
                     leng(i,ks) = min( vk*zi(i,ks), tunlramp*lbulk )    
                 endif
              end do
          end if
       end do ! k

       ! Now look whether STL extends to ground.  If STL extends to surf
       ! re-define master length scale,'lbulk' including surface interfa
       ! layer thickness, and re-calculate turbulent length scale, 'leng
       ! all STL interfaces again. Note that surface interface is assume
       ! always be STL if it is not CL.   
       
       belongst(i,pver+1) = .not. belongcv(i,pver+1)

       if( belongst(i,pver+1) ) then     ! kb = pver+1 (surface  STL)

           turbtype(i,pver+1) = 1        ! Surface is STL interface
          
           if( belongst(i,pver) ) then   ! STL includes interior
             ! 'kt' already defined above as the top interface of STL
               lbulk = z(i,kt-1)          
           else                          ! STL with no interior turbulen
               kt = pver+1
               lbulk = z(i,kt-1)
           end if

           ! PBL height : Layer mid-point just above the highest STL int
           ! Note in contrast to the surface based CL regime where  PBL 
           ! was defined at the top external interface, PBL height of  s
           ! based STL is defined as the layer mid-point.

           ktopbl(i) = kt - 1
           pblh(i)   = z(i,ktopbl(i))
           pblhp(i)  = 0.5_r8 * ( pi(i,ktopbl(i)) + pi(i,ktopbl(i)+1) ) 

           ! Re-calculate turbulent length scale including surface inter
           ! layer contribution to lbulk.

           do ks = kt, pver
              if( choice_tunl .eq. 'rampcl' ) then
                  tunlramp = tunl
              elseif( choice_tunl .eq. 'rampsl' ) then
                  tunlramp = max(1.e-3_r8,ctunl*tunl*exp(-log(ctunl)*ri(
                ! tunlramp = 0.065_r8 + 0.7_r8 * exp(-20._r8*ri(i,ks))
              else
                  tunlramp = tunl
              endif
              if( choice_leng .eq. 'origin' ) then
                  leng(i,ks) = ( (vk*zi(i,ks))**(-cleng) + (tunlramp*lbu
                ! leng(i,ks) = vk*zi(i,ks) / (1._r8+vk*zi(i,ks)/(tunlram
              else
                  leng(i,ks) = min( vk*zi(i,ks), tunlramp*lbulk )       
              endif
           end do ! ks

           ! Characteristic cumulus excess of surface-based STL.
           ! We may be able to use ustar for wpert.

           wpert(i) = 0._r8 
           tpert(i) = max(shflx(i)*rrho(i)/cpair*fak/ustar(i),0._r8) ! C
           qpert(i) = max(qflx(i)*rrho(i)*fak/ustar(i),0._r8)

           ipbl(i)  = 0._r8
           kpblh(i) = ktopbl(i)

       end if

       ! Calculate stability functions and energetics at the STL interfa
       ! except the surface. Note that tke(i,pver+1) and wcap(i,pver+1) 
       ! already calculated in the first part of 'caleddy', kvm(i,pver+1
       ! kvh(i,pver+1) were already initialized to be zero, bprod(i,pver
       ! & sprod(i,pver+1) were direcly calculated from the bflxs and us
       ! Note transport term is assumed to be negligible at STL interfac
           
       do k = 2, pver

          if( belongst(i,k) ) then

              turbtype(i,k) = 1    ! STL interfaces
              trma = alph3*alph4exs*ri(i,k) + 2._r8*b1*(alph2-alph4exs*a
              trmb = (alph3+alph4exs)*ri(i,k) + 2._r8*b1*(-alph5*ri(i,k)
              trmc = ri(i,k)
              det = max(trmb*trmb-4._r8*trma*trmc,0._r8)
              ! Sanity Check
              if( det .lt. 0._r8 ) then
                  write(iulog,*) 'The det < 0. for the STL in UW eddy_di
#ifdef WRF_PORT
                  call wrf_message(iulog)
#endif                   
                  stop
              end if                  
              gh = (-trmb + sqrt(det))/(2._r8*trma)
            ! gh = min(max(gh,-0.28_r8),0.0233_r8)
            ! gh = min(max(gh,-3.5334_r8),0.0233_r8)
              gh = min(max(gh,ghmin),0.0233_r8)
              sh = max(0._r8,alph5/(1._r8+alph3*gh))
              sm = max(0._r8,(alph1 + alph2*gh)/(1._r8+alph3*gh)/(1._r8+

              tke(i,k)   = b1*(leng(i,k)**2)*(-sh*n2(i,k)+sm*s2(i,k))
              tke(i,k)   = min(tke(i,k),tkemax)
              wcap(i,k)  = tke(i,k)/b1
              kvh(i,k)   = leng(i,k) * sqrt(tke(i,k)) * sh
              kvm(i,k)   = leng(i,k) * sqrt(tke(i,k)) * sm
              bprod(i,k) = -kvh(i,k) * n2(i,k)
              sprod(i,k) =  kvm(i,k) * s2(i,k)

              sm_aw(i,k) = sm/alph1     ! This is diagnostic output for 

          end if

       end do  ! k

       ! --------------------------------------------------- !
       ! End of treatment of Stable Turbulent Regime ( STL ) !
       ! --------------------------------------------------- !

       ! ---------------------------------------------------------------
       ! Re-computation of eddy diffusivity at the entrainment interface
       ! assuming that it is purely STL (0<Ri<0.19). Note even Ri>0.19, 
       ! turbulent can exist at the entrainment interface since 'Sh,Sm' 
       ! do not necessarily go to zero even when Ri>0.19. Since Ri can  
       ! be fairly larger than 0.19 at the entrainment interface, I     
       ! should set minimum value of 'tke' to be 0. in order to prevent 
       ! sqrt(tke) from being imaginary.                                
       ! ---------------------------------------------------------------

       ! goto 888

         do k = 2, pver

         if( ( turbtype(i,k) .eq. 3 ) .or. ( turbtype(i,k) .eq. 4 ) .or.
             ( turbtype(i,k) .eq. 5 ) ) then

             trma = alph3*alph4exs*ri(i,k) + 2._r8*b1*(alph2-alph4exs*al
             trmb = (alph3+alph4exs)*ri(i,k) + 2._r8*b1*(-alph5*ri(i,k)+
             trmc = ri(i,k)
             det  = max(trmb*trmb-4._r8*trma*trmc,0._r8)
             gh   = (-trmb + sqrt(det))/(2._r8*trma)
           ! gh   = min(max(gh,-0.28_r8),0.0233_r8)
           ! gh   = min(max(gh,-3.5334_r8),0.0233_r8)
             gh   = min(max(gh,ghmin),0.0233_r8)
             sh   = max(0._r8,alph5/(1._r8+alph3*gh))
             sm   = max(0._r8,(alph1 + alph2*gh)/(1._r8+alph3*gh)/(1._r8

             lbulk = z(i,k-1) - z(i,k)

             if( choice_tunl .eq. 'rampcl' ) then
                 tunlramp = tunl
             elseif( choice_tunl .eq. 'rampsl' ) then
                 tunlramp = max(1.e-3_r8,ctunl*tunl*exp(-log(ctunl)*ri(i
               ! tunlramp = 0.065_r8 + 0.7_r8*exp(-20._r8*ri(i,k))
             else
                 tunlramp = tunl
             endif
             if( choice_leng .eq. 'origin' ) then
                 leng_imsi = ( (vk*zi(i,k))**(-cleng) + (tunlramp*lbulk)
               ! leng_imsi = vk*zi(i,k) / (1._r8+vk*zi(i,k)/(tunlramp*lb
             else
                 leng_imsi = min( vk*zi(i,k), tunlramp*lbulk )          
             endif

             tke_imsi = b1*(leng_imsi**2)*(-sh*n2(i,k)+sm*s2(i,k))
             tke_imsi = min(max(tke_imsi,0._r8),tkemax)
             kvh_imsi = leng_imsi * sqrt(tke_imsi) * sh
             kvm_imsi = leng_imsi * sqrt(tke_imsi) * sm

             if( kvh(i,k) .lt. kvh_imsi ) then 
                 kvh(i,k)   =  kvh_imsi
                 kvm(i,k)   =  kvm_imsi
                 leng(i,k)  = leng_imsi
                 tke(i,k)   =  tke_imsi
                 wcap(i,k)  =  tke_imsi / b1
                 bprod(i,k) = -kvh_imsi * n2(i,k)
                 sprod(i,k) =  kvm_imsi * s2(i,k)
                 sm_aw(i,k) =  sm/alph1     ! This is diagnostic output 
                 turbtype(i,k) = 1          ! This was added on Dec.10.2
             endif

         end if

         end do

 ! 888   continue 

       ! ---------------------------------------------------------------
       ! End of recomputation of eddy diffusivity at entrainment interfa
       ! ---------------------------------------------------------------

       ! As an option, we can impose a certain minimum back-ground diffu

       ! do k = 1, pver+1
       !    kvh(i,k) = max(0.01_r8,kvh(i,k))
       !    kvm(i,k) = max(0.01_r8,kvm(i,k))
       ! enddo
 
       ! ---------------------------------------------------------------
       ! Diagnostic Output                                              
       ! Just for diagnostic purpose, calculate stability functions at  
       ! interface including surface. Instead of assuming neutral stabil
       ! explicitly calculate stability functions using an reverse proce
       ! starting from tkes(i) similar to the case of SRCL and SBCL in z
       ! Note that it is possible to calculate stability functions even 
       ! bflxs < 0. Note that this inverse method allows us to define Ri
       ! at the surface. Note also tkes(i) and sprod(i,pver+1) are alway
       ! positive values by limiters (e.g., ustar_min = 0.01).          
       ! Dec.12.2006 : Also just for diagnostic output, re-set          
       ! 'bprod(i,pver+1)= bflxs(i)' here. Note that this setting does n
       ! influence numerical calculation at all - it is just for diagnos
       ! output.                                                        
       ! ---------------------------------------------------------------

       bprod(i,pver+1) = bflxs(i)
              
       gg = 0.5_r8*vk*z(i,pver)*bprod(i,pver+1)/(tkes(i)**(3._r8/2._r8))
       if( abs(alph5-gg*alph3) .le. 1.e-7_r8 ) then
         ! gh = -0.28_r8
           if( bprod(i,pver+1) .gt. 0._r8 ) then
               gh = -3.5334_r8
           else
               gh = ghmin
           endif
       else    
           gh = gg/(alph5-gg*alph3)
       end if 

     ! gh = min(max(gh,-0.28_r8),0.0233_r8)
       if( bprod(i,pver+1) .gt. 0._r8 ) then
           gh = min(max(gh,-3.5334_r8),0.0233_r8)
       else
           gh = min(max(gh,ghmin),0.0233_r8)
       endif

       gh_a(i,pver+1) = gh     
       sh_a(i,pver+1) = max(0._r8,alph5/(1._r8+alph3*gh))
       if( bprod(i,pver+1) .gt. 0._r8 ) then       
           sm_a(i,pver+1) = max(0._r8,(alph1+alph2*gh)/(1._r8+alph3*gh)/
       else
           sm_a(i,pver+1) = max(0._r8,(alph1+alph2*gh)/(1._r8+alph3*gh)/
       endif
       sm_aw(i,pver+1) = sm_a(i,pver+1)/alph1
       ri_a(i,pver+1)  = -(sm_a(i,pver+1)/sh_a(i,pver+1))*(bprod(i,pver+

       do k = 1, pver
          if( ri(i,k) .lt. 0._r8 ) then
              trma = alph3*alph4*ri(i,k) + 2._r8*b1*(alph2-alph4*alph5*r
              trmb = (alph3+alph4)*ri(i,k) + 2._r8*b1*(-alph5*ri(i,k)+al
              trmc = ri(i,k)
              det  = max(trmb*trmb-4._r8*trma*trmc,0._r8)
              gh   = (-trmb + sqrt(det))/(2._r8*trma)
              gh   = min(max(gh,-3.5334_r8),0.0233_r8)
              gh_a(i,k) = gh
              sh_a(i,k) = max(0._r8,alph5/(1._r8+alph3*gh))
              sm_a(i,k) = max(0._r8,(alph1+alph2*gh)/(1._r8+alph3*gh)/(1
              ri_a(i,k) = ri(i,k)
          else
              if( ri(i,k) .gt. ricrit ) then
                  gh_a(i,k) = ghmin
                  sh_a(i,k) = 0._r8
                  sm_a(i,k) = 0._r8
                  ri_a(i,k) = ri(i,k)
              else
                  trma = alph3*alph4exs*ri(i,k) + 2._r8*b1*(alph2-alph4e
                  trmb = (alph3+alph4exs)*ri(i,k) + 2._r8*b1*(-alph5*ri(
                  trmc = ri(i,k)
                  det  = max(trmb*trmb-4._r8*trma*trmc,0._r8)
                  gh   = (-trmb + sqrt(det))/(2._r8*trma)
                  gh   = min(max(gh,ghmin),0.0233_r8)
                  gh_a(i,k) = gh
                  sh_a(i,k) = max(0._r8,alph5/(1._r8+alph3*gh))
                  sm_a(i,k) = max(0._r8,(alph1+alph2*gh)/(1._r8+alph3*gh
                  ri_a(i,k) = ri(i,k)
              endif
          endif

       end do

       do k = 1, pver + 1
          turbtype_f(i,k) = real(turbtype(i,k))
       end do

    end do   ! End of column index loop, i 

    return

    end subroutine caleddy

    !===================================================================
    !                                                                   
    !===================================================================

    subroutine exacol( pcols, pver, ncol, ri, bflxs, minpblh, zi, ktop, 

    ! ------------------------------------------------------------------
    ! Object : Find unstable CL regimes and determine the indices       
    !          kbase, ktop which delimit these unstable layers :        
    !          ri(kbase) > 0 and ri(ktop) > 0, but ri(k) < 0 for ktop < 
    ! Author : Chris  Bretherton 08/2000,                               
    !          Sungsu Park       08/2006, 11/2008                       
    !-------------------------------------------------------------------

    implicit none

    ! --------------- !
    ! Input variables !
    ! --------------- !

    integer,  intent(in) :: pcols                  ! Number of atmospher
    integer,  intent(in) :: pver                   ! Number of atmospher
    integer,  intent(in) :: ncol                   ! Number of atmospher

    real(r8), intent(in) :: ri(pcols,pver)         ! Moist gradient Rich
    real(r8), intent(in) :: bflxs(pcols)           ! Buoyancy flux at su
    real(r8), intent(in) :: minpblh(pcols)         ! Minimum PBL height 
    real(r8), intent(in) :: zi(pcols,pver+1)       ! Interface heights

    ! ---------------- !
    ! Output variables !      
    ! ---------------- !

    integer, intent(out) :: kbase(pcols,ncvmax)    ! External interface 
    integer, intent(out) :: ktop(pcols,ncvmax)     ! External interface 
    integer, intent(out) :: ncvfin(pcols)          ! Total number of CLs

    ! --------------- !
    ! Local variables !
    ! --------------- !

    integer              :: i
    integer              :: k
    integer              :: ncv
    real(r8)             :: rimaxentr
    real(r8)             :: riex(pver+1)           ! Column Ri profile e

    ! ----------------------- !
    ! Main Computation Begins !
    ! ----------------------- !

    do i = 1, ncol
       ncvfin(i) = 0
       do ncv = 1, ncvmax
          ktop(i,ncv)  = 0
          kbase(i,ncv) = 0
       end do
    end do

    ! ------------------------------------------------------ !
    ! Find CL regimes starting from the surface going upward !
    ! ------------------------------------------------------ !
    
    rimaxentr = 0._r8   
    
    do i = 1, ncol

       riex(2:pver) = ri(i,2:pver)

       ! Below allows consistent treatment of surface and other interfac
       ! Simply, if surface buoyancy flux is positive, Ri of surface is 

       riex(pver+1) = rimaxentr - bflxs(i) 

       ncv = 0
       k   = pver + 1 ! Work upward from surface interface

       do while ( k .gt. ntop_turb + 1 )

        ! Below means that if 'bflxs > 0' (do not contain '=' sign), sur
        ! interface is energetically interior surface. 
       
          if( riex(k) .lt. rimaxentr ) then 

              ! Identify a new CL

              ncv = ncv + 1

              ! First define 'kbase' as the first interface below the lo
              ! Thus, Richardson number at 'kbase' is positive.

              kbase(i,ncv) = min(k+1,pver+1)

              ! Decrement k until top unstable level

              do while( riex(k) .lt. rimaxentr .and. k .gt. ntop_turb + 
                 k = k - 1
              end do

              ! ktop is the first interface above upper-most unstable in
              ! Thus, Richardson number at 'ktop' is positive. 

              ktop(i,ncv) = k
             
          else

              ! Search upward for a CL.

              k = k - 1

          end if

       end do ! End of CL regime finding for each atmospheric column

       ncvfin(i) = ncv    

    end do  ! End of atmospheric column do loop

    return 

    end subroutine exacol

    !===================================================================
    !                                                                   
    !===================================================================
    
    subroutine zisocl( pcols  , pver  , long ,                          
                       z      , zi    , n2   ,  s2      ,               
                       bprod  , sprod , bflxs,  tkes    ,               
                       ncvfin , kbase , ktop ,  belongcv,               
                       ricl   , ghcl  , shcl ,  smcl    ,               
                       lbrk   , wbrk  , ebrk ,  extend  , extend_up, ext

    !-------------------------------------------------------------------
    ! Object : This 'zisocl' vertically extends original CLs identified 
    !          'exacol' using a merging test based on either 'wint' or '
    !          and identify new CL regimes. Similar to the case of 'exac
    !          CL regime index increases with height.  After identifying
    !          CL regimes ( kbase, ktop, ncvfin ),calculate CL internal 
    !          energetics (lbrk : energetic thickness integral, wbrk, eb
    !          and stability functions (ricl, ghcl, shcl, smcl) by inclu
    !          surface interfacial layer contribution when bflxs > 0.   
    !          that there are two options in the treatment of the energe
    !          of surface interfacial layer (use_dw_surf= 'true' or 'fal
    ! Author : Sungsu Park 08/2006, 11/2008                             
    !-------------------------------------------------------------------

    implicit none

    ! --------------- !    
    ! Input variables !
    ! --------------- !

    integer,  intent(in)   :: long                    ! Longitude of the
    integer,  intent(in)   :: pcols                   ! Number of atmosp
    integer,  intent(in)   :: pver                    ! Number of atmosp
    real(r8), intent(in)   :: z(pcols, pver)          ! Layer mid-point 
    real(r8), intent(in)   :: zi(pcols, pver+1)       ! Interface height
    real(r8), intent(in)   :: n2(pcols, pver)         ! Buoyancy frequen
    real(r8), intent(in)   :: s2(pcols, pver)         ! Shear frequency 
    real(r8), intent(in)   :: bprod(pcols,pver+1)     ! Buoyancy product
    real(r8), intent(in)   :: sprod(pcols,pver+1)     ! Shear production
    real(r8), intent(in)   :: bflxs(pcols)            ! Surface buoyancy
    real(r8), intent(in)   :: tkes(pcols)             ! TKE at the surfa

    ! ---------------------- !
    ! Input/output variables !
    ! ---------------------- !

    integer, intent(inout) :: kbase(pcols,ncvmax)     ! Base external in
    integer, intent(inout) :: ktop(pcols,ncvmax)      ! Top external int
    integer, intent(inout) :: ncvfin(pcols)           ! Total number of 

    ! ---------------- !
    ! Output variables !
    ! ---------------- !

    logical,  intent(out) :: belongcv(pcols,pver+1)   ! True if interfac
    real(r8), intent(out) :: ricl(pcols,ncvmax)       ! Mean Richardson 
    real(r8), intent(out) :: ghcl(pcols,ncvmax)       ! Half of normaliz
    real(r8), intent(out) :: shcl(pcols,ncvmax)       ! Galperin instabi
    real(r8), intent(out) :: smcl(pcols,ncvmax)       ! Galperin instabi
    real(r8), intent(out) :: lbrk(pcols,ncvmax)       ! Thickness of (en
    real(r8), intent(out) :: wbrk(pcols,ncvmax)       ! Mean normalized 
    real(r8), intent(out) :: ebrk(pcols,ncvmax)       ! Mean TKE of inte

    ! ------------------ !
    ! Internal variables !
    ! ------------------ !

    logical               :: extend                   ! True when CL is 
    logical               :: extend_up                ! True when CL is 
    logical               :: extend_dn                ! True when CL is 
    logical               :: bottom                   ! True when CL bas

    integer               :: i                        ! Local index for 
    integer               :: ncv                      ! CL Index increas
    integer               :: incv
    integer               :: k
    integer               :: kb                       ! Local index for 
    integer               :: kt                       ! Local index for 
    integer               :: ncvinit                  ! Value of ncv at 
    integer               :: cntu                     ! Number of merged
    integer               :: cntd                     ! Number of merged
    integer               :: kbinc                    ! Index for incorp
    integer               :: ktinc                    ! Index for incorp

    real(r8)              :: wint                     ! Normalized TKE o
    real(r8)              :: dwinc                    ! Normalized TKE o
    real(r8)              :: dw_surf                  ! Normalized TKE o
    real(r8)              :: dzinc
    real(r8)              :: gh
    real(r8)              :: sh
    real(r8)              :: sm
    real(r8)              :: gh_surf                  ! Half of normaliz
    real(r8)              :: sh_surf                  ! Galperin instabi
    real(r8)              :: sm_surf                  ! Galperin instabi
    real(r8)              :: l2n2                     ! Vertical integra
    real(r8)              :: l2s2                     ! Vertical integra
    real(r8)              :: dl2n2                    ! Vertical integra
    real(r8)              :: dl2s2                    ! Vertical integra
    real(r8)              :: dl2n2_surf               ! 'dl2n2' defined 
    real(r8)              :: dl2s2_surf               ! 'dl2s2' defined 
    real(r8)              :: lint                     ! Thickness of (en
    real(r8)              :: dlint                    ! Interfacial laye
    real(r8)              :: dlint_surf               ! Surface interfac
    real(r8)              :: lbulk                    ! Master Length Sc
    real(r8)              :: lz                       ! Turbulent length
    real(r8)              :: ricll                    ! Mean Richardson 
    real(r8)              :: trma
    real(r8)              :: trmb
    real(r8)              :: trmc
    real(r8)              :: det
    real(r8)              :: zbot                     ! Height of CL bas
    real(r8)              :: l2rat                    ! Square of ratio 
    real(r8)              :: gg                       ! Intermediate var
    real(r8)              :: tunlramp                 ! Ramping tunl

    ! ----------------------- !
    ! Main Computation Begins !
    ! ----------------------- ! 

    i = long

    ! Initialize main output variables
    
    do k = 1, ncvmax
       ricl(i,k) = 0._r8
       ghcl(i,k) = 0._r8
       shcl(i,k) = 0._r8
       smcl(i,k) = 0._r8
       lbrk(i,k) = 0._r8
       wbrk(i,k) = 0._r8
       ebrk(i,k) = 0._r8
    end do
    extend    = .false.
    extend_up = .false.
    extend_dn = .false.

    ! ----------------------------------------------------------- !
    ! Loop over each CL to see if any of them need to be extended !
    ! ----------------------------------------------------------- !

    ncv = 1

    do while( ncv .le. ncvfin(i) )

       ncvinit = ncv
       cntu    = 0
       cntd    = 0
       kb      = kbase(i,ncv) 
       kt      = ktop(i,ncv)
       
       ! ---------------------------------------------------------------
       ! Calculation of CL interior energetics including surface before 
       ! ---------------------------------------------------------------
       ! Note that the contribution of interior interfaces (not surface)
       ! accounted by using '-sh*l2n2 + sm*l2s2' while the contribution 
       ! accounted by using 'dwsurf = tkes/b1' when bflxs > 0. This appr
       ! reasonable. Another possible alternative,  which seems to be al
       ! is to calculate 'dl2n2_surf'  and  'dl2s2_surf' of surface inte
       ! separately, and this contribution is explicitly added by initia
       ! 'l2s2' not by zero, but by 'dl2n2_surf' and 'ds2n2_surf' below.
       ! time, 'dwsurf' should be excluded in 'wint' calculation below. 
       ! between two approaches is that in case of the latter approach, 
       ! of surface interfacial layer to the CL mean stability function 
       ! are explicitly included while the first approach is not. In thi
       ! second approach seems to be more conceptually consistent,   but
       ! (Sungsu) will keep the first default approach. There is a switc
       ! 'use_dw_surf' at the first part of eddy_diff.F90 chosing one of
       ! these two options.                                             
       ! ---------------------------------------------------------------
       
       ! ------------------------------------------------------ !   
       ! Step 0: Calculate surface interfacial layer energetics !
       ! ------------------------------------------------------ !

       lbulk      = zi(i,kt) - zi(i,kb)
       dlint_surf = 0._r8
       dl2n2_surf = 0._r8
       dl2s2_surf = 0._r8
       dw_surf    = 0._r8
       if( kb .eq. pver+1 ) then

           if( bflxs(i) .gt. 0._r8 ) then

               ! Calculate stability functions of surface interfacial la
               ! from the given 'bprod(i,pver+1)' and 'sprod(i,pver+1)' 
               ! inverse approach. Since alph5>0 and alph3<0, denominato
               ! gg is always positive if bprod(i,pver+1)>0.            

               gg    = 0.5_r8*vk*z(i,pver)*bprod(i,pver+1)/(tkes(i)**(3.
               gh    = gg/(alph5-gg*alph3)
             ! gh    = min(max(gh,-0.28_r8),0.0233_r8)
               gh    = min(max(gh,-3.5334_r8),0.0233_r8)
               sh    = alph5/(1._r8+alph3*gh)
               sm    = (alph1 + alph2*gh)/(1._r8+alph3*gh)/(1._r8+alph4*
               ricll = min(-(sm/sh)*(bprod(i,pver+1)/sprod(i,pver+1)),ri

               ! Calculate surface interfacial layer contribution to CL 
               ! energetics. By construction, 'dw_surf = -dl2n2_surf + d
               ! is exactly satisfied, which corresponds to assuming tur
               ! length scale of surface interfacial layer = vk * z(i,pv
               ! 'dl2n2_surf','dl2s2_surf','dw_surf' include thickness p

               dlint_surf = z(i,pver)
               dl2n2_surf = -vk*(z(i,pver)**2)*bprod(i,pver+1)/(sh*sqrt(
               dl2s2_surf =  vk*(z(i,pver)**2)*sprod(i,pver+1)/(sm*sqrt(
               dw_surf    = (tkes(i)/b1)*z(i,pver) 

           else

               ! Note that this case can happen when surface is an exter
               ! interface of CL.
               lbulk = zi(i,kt) - z(i,pver)

           end if

       end if
           
       ! ------------------------------------------------------ !   
       ! Step 1: Include surface interfacial layer contribution !
       ! ------------------------------------------------------ !
       
       lint = dlint_surf
       l2n2 = dl2n2_surf
       l2s2 = dl2s2_surf          
       wint = dw_surf
       if( use_dw_surf ) then
           l2n2 = 0._r8
           l2s2 = 0._r8
       else
           wint = 0._r8
       end if    
       
       ! ---------------------------------------------------------------
       ! Step 2. Include the contribution of 'pure internal interfaces' 
       ! ---------------------------------------------------------------
       
       if( kt .lt. kb - 1 ) then ! The case of non-SBCL.
                              
           do k = kb - 1, kt + 1, -1       
              if( choice_tunl .eq. 'rampcl' ) then
                ! Modification : I simply used the average tunlramp betw
                  tunlramp = 0.5_r8*(1._r8+ctunl)*tunl
              elseif( choice_tunl .eq. 'rampsl' ) then
                  tunlramp = ctunl*tunl
                ! tunlramp = 0.765_r8
              else
                  tunlramp = tunl
              endif
              if( choice_leng .eq. 'origin' ) then
                  lz = ( (vk*zi(i,k))**(-cleng) + (tunlramp*lbulk)**(-cl
                ! lz = vk*zi(i,k) / (1._r8+vk*zi(i,k)/(tunlramp*lbulk))
              else
                  lz = min( vk*zi(i,k), tunlramp*lbulk )              
              endif
              dzinc = z(i,k-1) - z(i,k)
              l2n2  = l2n2 + lz*lz*n2(i,k)*dzinc
              l2s2  = l2s2 + lz*lz*s2(i,k)*dzinc
              lint  = lint + dzinc
           end do

           ! Calculate initial CL stability functions (gh,sh,sm) and net
           ! internal energy of CL including surface contribution if any

         ! Modification : It seems that below cannot be applied when ric
         !                May need future generalization.

           ricll = min(l2n2/max(l2s2,ntzero),ricrit) ! Mean Ri of intern
           trma  = alph3*alph4*ricll+2._r8*b1*(alph2-alph4*alph5*ricll)
           trmb  = ricll*(alph3+alph4)+2._r8*b1*(-alph5*ricll+alph1)
           trmc  = ricll
           det   = max(trmb*trmb-4._r8*trma*trmc,0._r8)
           gh    = (-trmb + sqrt(det))/2._r8/trma
         ! gh    = min(max(gh,-0.28_r8),0.0233_r8)
           gh    = min(max(gh,-3.5334_r8),0.0233_r8)
           sh    = alph5/(1._r8+alph3*gh)
           sm    = (alph1 + alph2*gh)/(1._r8+alph3*gh)/(1._r8+alph4*gh)
           wint  = wint - sh*l2n2 + sm*l2s2 

       else ! The case of SBCL
 
           ! If there is no pure internal interface, use only surface in
           ! values. However, re-set surface interfacial values such  th
           ! be used in the merging tests (either based on 'wint' or 'l2
           ! in such that surface interfacial energy is not double-count
           ! Note that regardless of the choise of 'use_dw_surf', below 
           ! kept as it is below, for consistent merging test of extendi
       
           lint = dlint_surf
           l2n2 = dl2n2_surf
           l2s2 = dl2s2_surf 
           wint = dw_surf

           ! Aug.29.2006 : Only for the purpose of merging test of exten
           ! based on 'l2n2', re-define 'l2n2' of surface interfacial la
           ! 'wint'. This part is designed for similar treatment of merg
           ! the original 'eddy_diff.F90' code,  where 'l2n2' of SBCL wa
           ! as 'l2n2 = - wint / sh'. Note that below block is used only
           ! surface buoyancy production 'bprod(i,pver+1)' is NOT includ
           ! calculation of surface TKE in the initialization of 'bprod(
           ! in the main subroutine ( even though bflxs > 0 ), and (2) t
           ! current scheme be similar to the previous scheme in the tre
           ! extending-merging test of SBCL based on 'l2n2'. Otherwise b
           ! must be commented out. Note at this stage, correct non-zero
           ! 'sh' has been already computed.      

           if( choice_tkes .eq. 'ebprod' ) then
               l2n2 = - wint / sh 
           endif
           
       endif
           
       ! Set consistent upper limits on 'l2n2' and 'l2s2'. Below limits 
       ! reasonable since l2n2 of CL interior interface is always negati

       l2n2 = -min(-l2n2, tkemax*lint/(b1*sh))
       l2s2 =  min( l2s2, tkemax*lint/(b1*sm))
       
       ! Note that at this stage, ( gh, sh, sm )  are the values of surf
       ! interfacial layer if there is no pure internal interface, while
       ! there is pure internal interface, ( gh, sh, sm ) are the values
       ! pure CL interfaces or the values that include both the CL inter
       ! interfaces and surface interfaces, depending on the 'use_dw_sur
       
       ! ---------------------------------------------------------------
       ! Perform vertical extension-merging process                     
       ! ---------------------------------------------------------------
       ! During the merging process, we assumed ( lbulk, sh, sm ) of CL 
       ! interfaces are the same as the ones of the original merging CL.
       ! an inevitable approximation since we don't know  ( sh, sm ) of 
       ! interfaces at this stage.     Note that current default merging
       ! purely based on buoyancy production without including shear pro
       ! since we used 'l2n2' instead of 'wint' as a merging parameter. 
       ! merging test based on 'wint' maybe conceptually more attractabl
       ! Downward CL merging process is identical to the upward merging 
       ! but when the base of extended CL reaches to the surface, surfac
       ! facial layer contribution to the energetic of extended CL must 
       ! carefully depending on the sign of surface buoyancy flux. The c
       ! tion of surface interfacial layer energetic is included to the 
       ! energetics of merging CL only when bflxs > 0.                  
       ! ---------------------------------------------------------------
       
       ! ---------------------------- !
       ! Step 1. Extend the CL upward !
       ! ---------------------------- !
       
       extend = .false.    ! This will become .true. if CL top or base i

       ! Calculate contribution of potentially incorporable CL top inter

       if( choice_tunl .eq. 'rampcl' ) then
           tunlramp = 0.5_r8*(1._r8+ctunl)*tunl
       elseif( choice_tunl .eq. 'rampsl' ) then
           tunlramp = ctunl*tunl
         ! tunlramp = 0.765_r8
       else
           tunlramp = tunl
       endif
       if( choice_leng .eq. 'origin' ) then
           lz = ( (vk*zi(i,kt))**(-cleng) + (tunlramp*lbulk)**(-cleng) )
         ! lz = vk*zi(i,kt) / (1._r8+vk*zi(i,kt)/(tunlramp*lbulk))
       else
           lz = min( vk*zi(i,kt), tunlramp*lbulk )              
       endif

       dzinc = z(i,kt-1)-z(i,kt)
       dl2n2 = lz*lz*n2(i,kt)*dzinc
       dl2s2 = lz*lz*s2(i,kt)*dzinc
       dwinc = -sh*dl2n2 + sm*dl2s2

       ! ------------ !
       ! Merging Test !
       ! ------------ !
 
     ! do while (  dwinc .gt. ( rinc*dzinc*wint/(lint+(1._r8-rinc)*dzinc
     ! do while ( -dl2n2 .gt. (-rinc*dzinc*l2n2/(lint+(1._r8-rinc)*dzinc
#ifndef WRF_PORT
       do while ( -dl2n2 .gt. (-rinc*l2n2/(1._r8-rinc)) )               
#else
       do while ( -dl2n2 .gt. (-rinc*l2n2/(1._r8-rinc)) .and. kt-1 .gt. 
#endif

          ! Add contribution of top external interface to interior energ
          ! Note even when we chose 'use_dw_surf='true.', the contributi
          ! of surface interfacial layer to 'l2n2' and 'l2s2' are includ
          ! here. However it is not double counting of surface interfaci
          ! energy : surface interfacial layer energy is counted in 'win
          ! formula and 'l2n2' is just used for performing merging test 
          ! this 'do while' loop.     

          lint = lint + dzinc
          l2n2 = l2n2 + dl2n2
          l2n2 = -min(-l2n2, tkemax*lint/(b1*sh))
          l2s2 = l2s2 + dl2s2
          wint = wint + dwinc

          ! Extend top external interface of CL upward after merging

          kt        = kt - 1
          extend    = .true.
          extend_up = .true.
          if( kt .eq. ntop_turb ) then
              write(iulog,*) 'zisocl: Error: Tried to extend CL to the m
#ifdef WRF_PORT
              call wrf_message(iulog)
#endif 
              stop
          end if

          ! If the top external interface of extending CL is the same as
          ! top interior interface of the overlying CL, overlying CL wil
          ! automatically merged. Then,reduce total number of CL regime 
          ! and increase 'cntu'(number of merged CLs during upward exten
          ! by 1.
 
          ktinc = kbase(i,ncv+cntu+1) - 1  ! Lowest interior interface o

          if( kt .eq. ktinc ) then

              do k = kbase(i,ncv+cntu+1) - 1, ktop(i,ncv+cntu+1) + 1, -1

                 if( choice_tunl .eq. 'rampcl' ) then
                     tunlramp = 0.5_r8*(1._r8+ctunl)*tunl
                 elseif( choice_tunl .eq. 'rampsl' ) then
                     tunlramp = ctunl*tunl
                   ! tunlramp = 0.765_r8
                 else
                     tunlramp = tunl
                 endif
                 if( choice_leng .eq. 'origin' ) then
                     lz = ( (vk*zi(i,k))**(-cleng) + (tunlramp*lbulk)**(
                   ! lz = vk*zi(i,k) / (1._r8+vk*zi(i,k)/(tunlramp*lbulk
                 else
                     lz = min( vk*zi(i,k), tunlramp*lbulk )             
                 endif

                 dzinc = z(i,k-1)-z(i,k)
                 dl2n2 = lz*lz*n2(i,k)*dzinc
                 dl2s2 = lz*lz*s2(i,k)*dzinc
                 dwinc = -sh*dl2n2 + sm*dl2s2

                 lint = lint + dzinc
                 l2n2 = l2n2 + dl2n2
                 l2n2 = -min(-l2n2, tkemax*lint/(b1*sh))
                 l2s2 = l2s2 + dl2s2
                 wint = wint + dwinc

              end do 

              kt        = ktop(i,ncv+cntu+1) 
              ncvfin(i) = ncvfin(i) - 1
              cntu      = cntu + 1
        
          end if

          ! Again, calculate the contribution of potentially incorporata
          ! top external interface of CL regime.

          if( choice_tunl .eq. 'rampcl' ) then
              tunlramp = 0.5_r8*(1._r8+ctunl)*tunl
          elseif( choice_tunl .eq. 'rampsl' ) then
              tunlramp = ctunl*tunl
            ! tunlramp = 0.765_r8
          else
              tunlramp = tunl
          endif
          if( choice_leng .eq. 'origin' ) then
              lz = ( (vk*zi(i,kt))**(-cleng) + (tunlramp*lbulk)**(-cleng
            ! lz = vk*zi(i,kt) / (1._r8+vk*zi(i,kt)/(tunlramp*lbulk))
          else
              lz = min( vk*zi(i,kt), tunlramp*lbulk )              
          endif

          dzinc = z(i,kt-1)-z(i,kt)
          dl2n2 = lz*lz*n2(i,kt)*dzinc
          dl2s2 = lz*lz*s2(i,kt)*dzinc
          dwinc = -sh*dl2n2 + sm*dl2s2

       end do   ! End of upward merging test 'do while' loop

       ! Update CL interface indices appropriately if any CL was merged.
       ! Note that below only updated the interface index of merged CL,
       ! not the original merging CL.  Updates of 'kbase' and 'ktop' of 
       ! the original merging CL  will be done after finishing downward
       ! extension also later.

       if( cntu .gt. 0 ) then
           do incv = 1, ncvfin(i) - ncv
              kbase(i,ncv+incv) = kbase(i,ncv+cntu+incv)
              ktop(i,ncv+incv)  = ktop(i,ncv+cntu+incv)
           end do
       end if

       ! ------------------------------ !
       ! Step 2. Extend the CL downward !
       ! ------------------------------ !
       
       if( kb .ne. pver + 1 ) then

           ! Calculate contribution of potentially incorporable CL base 

           if( choice_tunl .eq. 'rampcl' ) then
               tunlramp = 0.5_r8*(1._r8+ctunl)*tunl
           elseif( choice_tunl .eq. 'rampsl' ) then
               tunlramp = ctunl*tunl
             ! tunlramp = 0.765_r8
           else
               tunlramp = tunl
           endif
           if( choice_leng .eq. 'origin' ) then
               lz = ( (vk*zi(i,kb))**(-cleng) + (tunlramp*lbulk)**(-clen
             ! lz = vk*zi(i,kb) / (1._r8+vk*zi(i,kb)/(tunlramp*lbulk))
           else
               lz = min( vk*zi(i,kb), tunlramp*lbulk )              
           endif

           dzinc = z(i,kb-1)-z(i,kb)
           dl2n2 = lz*lz*n2(i,kb)*dzinc
           dl2s2 = lz*lz*s2(i,kb)*dzinc
           dwinc = -sh*dl2n2 + sm*dl2s2

           ! ------------ ! 
           ! Merging test !
           ! ------------ ! 

           ! In the below merging tests, I must keep '.and.(kb.ne.pver+1
           ! since 'kb' is continuously updated within the 'do while' lo
           ! whenever CL base is merged.

         ! do while( (  dwinc .gt. ( rinc*dzinc*wint/(lint+(1._r8-rinc)*
         ! do while( ( -dl2n2 .gt. (-rinc*dzinc*l2n2/(lint+(1._r8-rinc)*
         !             .and.(kb.ne.pver+1))
           do while( ( -dl2n2 .gt. (-rinc*l2n2/(1._r8-rinc)) ) &        
                       .and.(kb.ne.pver+1))

              ! Add contributions from interfacial layer kb to CL interi

              lint = lint + dzinc
              l2n2 = l2n2 + dl2n2
              l2n2 = -min(-l2n2, tkemax*lint/(b1*sh))
              l2s2 = l2s2 + dl2s2
              wint = wint + dwinc

              ! Extend the base external interface of CL downward after 

              kb        =  kb + 1
              extend    = .true.
              extend_dn = .true.

              ! If the base external interface of extending CL is the sa
              ! base interior interface of the underlying CL, underlying
              ! be automatically merged. Then, reduce total number of CL
              ! For a consistent treatment with 'upward' extension,  I s
              ! 'kbinc = kbase(i,ncv-1) - 1' instead of 'ktop(i,ncv-1) +
              ! However, it seems that these two methods produce the sam
              ! Note also that in contrast to upward merging, the decrea
              ! should be performed here.
              ! Note that below formula correctly works even when upperl
              ! regime incorporates below SBCL.

              kbinc = 0
              if( ncv .gt. 1 ) kbinc = ktop(i,ncv-1) + 1
              if( kb .eq. kbinc ) then

                  do k =  ktop(i,ncv-1) + 1, kbase(i,ncv-1) - 1

                     if( choice_tunl .eq. 'rampcl' ) then
                         tunlramp = 0.5_r8*(1._r8+ctunl)*tunl
                     elseif( choice_tunl .eq. 'rampsl' ) then
                         tunlramp = ctunl*tunl
                       ! tunlramp = 0.765_r8
                     else
                         tunlramp = tunl
                     endif
                     if( choice_leng .eq. 'origin' ) then
                         lz = ( (vk*zi(i,k))**(-cleng) + (tunlramp*lbulk
                       ! lz = vk*zi(i,k) / (1._r8+vk*zi(i,k)/(tunlramp*l
                     else
                         lz = min( vk*zi(i,k), tunlramp*lbulk )         
                     endif

                     dzinc = z(i,k-1)-z(i,k)
                     dl2n2 = lz*lz*n2(i,k)*dzinc
                     dl2s2 = lz*lz*s2(i,k)*dzinc
                     dwinc = -sh*dl2n2 + sm*dl2s2

                     lint = lint + dzinc
                     l2n2 = l2n2 + dl2n2
                     l2n2 = -min(-l2n2, tkemax*lint/(b1*sh))
                     l2s2 = l2s2 + dl2s2
                     wint = wint + dwinc

                  end do 

                  ! We are incorporating interior of CL ncv-1, so merge
                  ! this CL into the current CL.

                  kb        = kbase(i,ncv-1)
                  ncv       = ncv - 1
                  ncvfin(i) = ncvfin(i) -1
                  cntd      = cntd + 1

              end if

              ! Calculate the contribution of potentially incorporatable
              ! base external interface. Calculate separately when the b
              ! of extended CL is surface and non-surface.
             
              if( kb .eq. pver + 1 ) then 

                  if( bflxs(i) .gt. 0._r8 ) then 
                      ! Calculate stability functions of surface interfa
                      gg = 0.5_r8*vk*z(i,pver)*bprod(i,pver+1)/(tkes(i)*
                      gh_surf = gg/(alph5-gg*alph3)
                    ! gh_surf = min(max(gh_surf,-0.28_r8),0.0233_r8)
                      gh_surf = min(max(gh_surf,-3.5334_r8),0.0233_r8)
                      sh_surf = alph5/(1._r8+alph3*gh_surf)
                      sm_surf = (alph1 + alph2*gh_surf)/(1._r8+alph3*gh_
                      ! Calculate surface interfacial layer contribution
                      ! it exactly becomes 'dw_surf = -dl2n2_surf + ds2n
                      dlint_surf = z(i,pver)
                      dl2n2_surf = -vk*(z(i,pver)**2._r8)*bprod(i,pver+1
                      dl2s2_surf =  vk*(z(i,pver)**2._r8)*sprod(i,pver+1
                      dw_surf = (tkes(i)/b1)*z(i,pver) 
                  else
                      dlint_surf = 0._r8
                      dl2n2_surf = 0._r8
                      dl2s2_surf = 0._r8
                      dw_surf = 0._r8
                  end if
                  ! If (kb.eq.pver+1), updating of CL internal energetic
                  ! performed here inside of 'do while' loop, since 'do 
                  ! contains the constraint of '.and.(kb.ne.pver+1)',so 
                  ! CL internal energetics cannot be performed within th
                  ! loop when kb.eq.pver+1. Even though I updated all 'l
                  ! 'wint' below, only the updated 'wint' is used in the
                  ! numerical calculation.                
                  lint = lint + dlint_surf
                  l2n2 = l2n2 + dl2n2_surf
                  l2n2 = -min(-l2n2, tkemax*lint/(b1*sh))
                  l2s2 = l2s2 + dl2s2_surf 
                  wint = wint + dw_surf                
                
              else

                  if( choice_tunl .eq. 'rampcl' ) then
                      tunlramp = 0.5_r8*(1._r8+ctunl)*tunl
                  elseif( choice_tunl .eq. 'rampsl' ) then
                      tunlramp = ctunl*tunl
                    ! tunlramp = 0.765_r8
                  else
                      tunlramp = tunl
                  endif
                  if( choice_leng .eq. 'origin' ) then
                      lz = ( (vk*zi(i,kb))**(-cleng) + (tunlramp*lbulk)*
                    ! lz = vk*zi(i,kb) / (1._r8+vk*zi(i,kb)/(tunlramp*lb
                  else
                      lz = min( vk*zi(i,kb), tunlramp*lbulk )           
                  endif

                  dzinc = z(i,kb-1)-z(i,kb)
                  dl2n2 = lz*lz*n2(i,kb)*dzinc
                  dl2s2 = lz*lz*s2(i,kb)*dzinc
                  dwinc = -sh*dl2n2 + sm*dl2s2

              end if

          end do ! End of merging test 'do while' loop

          if( (kb.eq.pver+1) .and. (ncv.ne.1) ) then 
               write(iulog,*) 'Major mistake zisocl: the CL based at sur
#ifdef WRF_PORT
               call wrf_message(iulog)
#endif 
               stop
          end if

       end if   ! Done with bottom extension of CL 

       ! Update CL interface indices appropriately if any CL was merged.
       ! Note that below only updated the interface index of merged CL,
       ! not the original merging CL.  Updates of 'kbase' and 'ktop' of 
       ! the original merging CL  will be done later below. I should 
       ! check in detail if below index updating is correct or not.   

       if( cntd .gt. 0 ) then
           do incv = 1, ncvfin(i) - ncv
              kbase(i,ncv+incv) = kbase(i,ncvinit+incv)
              ktop(i,ncv+incv)  = ktop(i,ncvinit+incv)
           end do
       end if

       ! Sanity check for positive wint.

       if( wint .lt. 0.01_r8 ) then
           wint = 0.01_r8
       end if

       ! ---------------------------------------------------------------
       ! Finally update CL mean internal energetics including surface co
       ! after finishing all the CL extension-merging process.  As menti
       ! there are two possible ways in the treatment of surface interfa
       ! either through 'dw_surf' or 'dl2n2_surf and dl2s2_surf' by sett
       ! variable 'use_dw_surf' =.true. or .false.    In any cases, we s
       ! double counting of surface interfacial layer and one single con
       ! should be used throughout the program.                         
       ! ---------------------------------------------------------------

       if( extend ) then

           ktop(i,ncv)  = kt
           kbase(i,ncv) = kb

           ! ------------------------------------------------------ !   
           ! Step 1: Include surface interfacial layer contribution !
           ! ------------------------------------------------------ !   
          
           lbulk      = zi(i,kt) - zi(i,kb)
           dlint_surf = 0._r8
           dl2n2_surf = 0._r8
           dl2s2_surf = 0._r8
           dw_surf    = 0._r8
           if( kb .eq. pver + 1 ) then
               if( bflxs(i) .gt. 0._r8 ) then
                   ! Calculate stability functions of surface interfacia
                   gg = 0.5_r8*vk*z(i,pver)*bprod(i,pver+1)/(tkes(i)**(3
                   gh = gg/(alph5-gg*alph3)
                 ! gh = min(max(gh,-0.28_r8),0.0233_r8)
                   gh = min(max(gh,-3.5334_r8),0.0233_r8)
                   sh = alph5/(1._r8+alph3*gh)
                   sm = (alph1 + alph2*gh)/(1._r8+alph3*gh)/(1._r8+alph4
                   ! Calculate surface interfacial layer contribution. B
                   ! it exactly becomes 'dw_surf = -dl2n2_surf + ds2n2_s
                   dlint_surf = z(i,pver)
                   dl2n2_surf = -vk*(z(i,pver)**2._r8)*bprod(i,pver+1)/(
                   dl2s2_surf =  vk*(z(i,pver)**2._r8)*sprod(i,pver+1)/(
                   dw_surf    = (tkes(i)/b1)*z(i,pver) 
               else
                   lbulk = zi(i,kt) - z(i,pver)
               end if
           end if
           lint = dlint_surf
           l2n2 = dl2n2_surf
           l2s2 = dl2s2_surf
           wint = dw_surf
           if( use_dw_surf ) then
               l2n2 = 0._r8
               l2s2 = 0._r8
           else
               wint = 0._r8
           end if   
       
           ! -----------------------------------------------------------
           ! Step 2. Include the contribution of 'pure internal interfac
           ! -----------------------------------------------------------
          
           do k = kt + 1, kb - 1
              if( choice_tunl .eq. 'rampcl' ) then
                  tunlramp = 0.5_r8*(1._r8+ctunl)*tunl
              elseif( choice_tunl .eq. 'rampsl' ) then
                  tunlramp = ctunl*tunl
                ! tunlramp = 0.765_r8
              else
                  tunlramp = tunl
              endif
              if( choice_leng .eq. 'origin' ) then
                  lz = ( (vk*zi(i,k))**(-cleng) + (tunlramp*lbulk)**(-cl
                ! lz = vk*zi(i,k) / (1._r8+vk*zi(i,k)/(tunlramp*lbulk))
              else
                  lz = min( vk*zi(i,k), tunlramp*lbulk )              
              endif
              dzinc = z(i,k-1) - z(i,k)
              lint = lint + dzinc
              l2n2 = l2n2 + lz*lz*n2(i,k)*dzinc
              l2s2 = l2s2 + lz*lz*s2(i,k)*dzinc
           end do

           ricll = min(l2n2/max(l2s2,ntzero),ricrit)
           trma = alph3*alph4*ricll+2._r8*b1*(alph2-alph4*alph5*ricll)
           trmb = ricll*(alph3+alph4)+2._r8*b1*(-alph5*ricll+alph1)
           trmc = ricll
           det = max(trmb*trmb-4._r8*trma*trmc,0._r8)
           gh = (-trmb + sqrt(det))/2._r8/trma
         ! gh = min(max(gh,-0.28_r8),0.0233_r8)
           gh = min(max(gh,-3.5334_r8),0.0233_r8)
           sh = alph5 / (1._r8+alph3*gh)
           sm = (alph1 + alph2*gh)/(1._r8+alph3*gh)/(1._r8+alph4*gh)
           ! Even though the 'wint' after finishing merging was positive
           ! possible that re-calculated 'wint' here is negative.  In th
           ! correct 'wint' to be a small positive number
           wint = max( wint - sh*l2n2 + sm*l2s2, 0.01_r8 )

       end if

       ! ---------------------------------------------------------------
       ! Calculate final output variables of each CL (either has merged 
       ! ---------------------------------------------------------------

       lbrk(i,ncv) = lint
       wbrk(i,ncv) = wint/lint
       ebrk(i,ncv) = b1*wbrk(i,ncv)
       ebrk(i,ncv) = min(ebrk(i,ncv),tkemax)
       ricl(i,ncv) = ricll 
       ghcl(i,ncv) = gh 
       shcl(i,ncv) = sh
       smcl(i,ncv) = sm

       ! Increment counter for next CL. I should check if the increament
       ! below is reasonable or not, since whenever CL is merged during 
       ! extension process, 'ncv' is lowered down continuously within 'd
       ! But it seems that below 'ncv = ncv + 1' is perfectly correct.

       ncv = ncv + 1

    end do                   ! End of loop over each CL regime, ncv.

    ! ---------------------------------------------------------- !
    ! Re-initialize external interface indices which are not CLs !
    ! ---------------------------------------------------------- !

    do ncv = ncvfin(i) + 1, ncvmax
       ktop(i,ncv)  = 0
       kbase(i,ncv) = 0
    end do

    ! ------------------------------------------------ !
    ! Update CL interface identifiers, 'belongcv'      !
    ! CL external interfaces are also identified as CL !
    ! ------------------------------------------------ !

    do k = 1, pver + 1
       belongcv(i,k) = .false.
    end do

    do ncv = 1, ncvfin(i)
       do k = ktop(i,ncv), kbase(i,ncv)
          belongcv(i,k) = .true.
       end do
    end do

    return

    end subroutine zisocl

    real(r8) function compute_cubic(a,b,c)
    ! ------------------------------------------------------------------
    ! Solve canonical cubic : x^3 + a*x^2 + b*x + c = 0,  x = sqrt(e)/sq
    ! Set x = max(xmin,x) at the end                                    
    ! ------------------------------------------------------------------
    implicit none
    real(r8), intent(in)     :: a, b, c
    real(r8)  qq, rr, dd, theta, aa, bb, x1, x2, x3
    real(r8), parameter      :: xmin = 1.e-2_r8
    
    qq = (a**2-3._r8*b)/9._r8 
    rr = (2._r8*a**3 - 9._r8*a*b + 27._r8*c)/54._r8
    
    dd = rr**2 - qq**3
    if( dd .le. 0._r8 ) then
        theta = acos(rr/qq**(3._r8/2._r8))
        x1 = -2._r8*sqrt(qq)*cos(theta/3._r8) - a/3._r8
        x2 = -2._r8*sqrt(qq)*cos((theta+2._r8*3.141592)/3._r8) - a/3._r8
        x3 = -2._r8*sqrt(qq)*cos((theta-2._r8*3.141592)/3._r8) - a/3._r8
        compute_cubic = max(max(max(x1,x2),x3),xmin)        
        return
    else
        if( rr .ge. 0._r8 ) then
            aa = -(sqrt(rr**2-qq**3)+rr)**(1._r8/3._r8)
        else
            aa =  (sqrt(rr**2-qq**3)-rr)**(1._r8/3._r8)
        endif
        if( aa .eq. 0._r8 ) then
            bb = 0._r8
        else
            bb = qq/aa
        endif
        compute_cubic = max((aa+bb)-a/3._r8,xmin) 
        return
    endif

    return
    end function compute_cubic

END MODULE eddy_diff
