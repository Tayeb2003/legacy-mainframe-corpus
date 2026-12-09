! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICEN
! distributed with this code, or at http://mpas-dev.github.com/license.h
!
!=======================================================================
 module mpas_atmphys_vars
 use mpas_kind_types

 use NoahmpIOVarType
 
 implicit none
 public
 save


!mpas_atmphys_vars contains all local variables and arrays used in the p
!Laura D. Fowler (send comments to laura@ucar.edu).
!2013-05-01.
!
! add-ons and modifications:
! --------------------------
! * added the variables sf_surface_physics,alswvisdir_p,alswvisdif_p,als
!   swvisdif_p,swnirdir_p,and swnirdif_p to upgrade the RRTMG short wave
!   see definition of each individual variables below.
!   Laura D. Fowler (laura@ucar.edu) / 2013-03-11.
! * removed call to the updated Kain-Fritsch convection scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2013-05-29.
! * added the arrays o3clim_p for implementation of monthly-varying clim
!   long wave and short wave RRTMG radiation codes.
!   Laura D. Fowler (laura@ucar.edu) / 2013-07-08.
! * corrected definition of local variable dx_p.
!   Laura D. Fowler (laura@ucar.edu) / 2013-08-23.
! * renamed local variable conv_deep_scheme to convection_scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2014-09-18.
! * added empty subroutine atmphys_vars_init that does not do anything, 
!   compiling MPAS with some compilers.
!   Laura D. Fowler (laura@ucar.edu) / 2015-01-12.
! * added local variables needed for the Thompson parameterization of cl
!   Laura D. Fowler (laura@ucar.edu) / 2016-03-28.
! * added local variables needed for the Grell-Freitas parameterization 
! * Laura D. Fowler (laura@ucar.edu) / 2016-03-30.
! * added local arrays needed in the MYNN surface layer scheme and PBL s
!   Laura D. Fowler (laura@ucar.edu) / 2016-03-31.
! * added the logical ua_phys needed in the call to subroutine sfcdiags.
!   Laura D. Fowler (laura@ucar.edu) / 2016-05-13.
! * added the integers has_reqc,has_reqi,and has_reqs. when initialized 
!   water,cloud ice,and snow are calculated using the subroutines relcal
!   and rrtmg_swrad. when initialized to 1, the effective radii are calc
!   scheme instead. has_reqc,has_reqi,and has_reqs are initialized depen
!   Laura D. Fowler (laura@ucar.edu) / 2016-07-08.
! * added diagnostics of the effective radii for cloud water, cloud ice,
!   Laura D. Fowler (laura@ucar.edu) / 2016-07-08.
! * added the variables qvrad_p,qcrad_p,qirad_p, and qsrad_p which are t
!   and snow mixing ratios local to the calculation of the cloud fractio
!   Laura D. Fowler (laura@ucar.edu) / 2016-07-08.
! * added the variables rqvften and rthften which are the forcing tenden
!   parameterization of convection.
!   Laura D. Fowler (laura@ucar.edu) / 2016-09-20.
! * added local "_sea" arrays that are needed in the surface layer schem
!   grid cells with fractional seaice when config_frac_seaice is set to 
!   needed in the land surface scheme for handling grid cells with fract
!   set to true.
!   Laura D. Fowler (laura@ucar.edu) / 2016-10-03.
! * added local variable regime_hold to save the original value of varia
!   config_frac_seaice is set to true.
!   Laura D. Fowler (laura@ucar.edu) / 2016-10-21.
! * moved the declarations of arrays delta_p,wstar_p,uoce_p,and voce_p s
!   module_bl_ysu.F and module_bl_mynn.F.
!   Laura D. Fowler (laura@ucar.edu) / 2016-10-27.
! * added the variable opt_thcnd (option to treat thermal conductivity i
!   arrays to run the Noah LSM scheme from WRF version 3.9.0.
!   Laura D. Fowler (laura@ucar.edu) / 2017-01-27.
! * removed the initialization local variable gwdo_scheme. gwdo_scheme i
!   with config_gwdo_scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2017-02-16.
! * removed the initialization local variable lsm_scheme. lsm_scheme is 
!   with config_lsm_scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2017-02-16.
! * removed the initialization local variable sfclayer_scheme. sfclayer_
!   replaced with config_sfclayer_scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2017-02-16.
! * removed the initialization local variable pbl_scheme. pbl_scheme is 
!   replaced with config_pbl_scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2017-02-16.
! * removed the initialization local variable radt_cld_scheme. radt_cld_
!   replaced replaced with config_radt_cld_scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2017-02-16.
! * removed the initialization local variable radt_lw_scheme. radt_lw_sc
!   replaced replaced with config_radt_lw_scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2017-02-16.
! * removed the initialization local variable radt_sw_scheme. radt_sw_sc
!   replaced replaced with config_radt_sw_scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2017-02-16.
! * removed the initialization local variable convection_scheme. convect
!   replaced replaced with config_convection_scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2017-02-16.
! * removed the initialization local variable microp_scheme. microp_sche
!   replaced replaced with config_microp_scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2017-02-16.
! * add variables and arrays needed to the parameterization of seaice in
!   Laura D. Fowler (laura@ucar.edu) / 2017-02-19.
! * changed the option seaice_albedo_opt from 0 to 2 so that we can init
!   cells using the surface background albedo (see initialization of sfc
!   landuse_init_forMPAS).
!   Laura D. Fowler (laura@ucar.edu) / 2017-03-02.
! * added local variables for the mass-weighted mean velocities for rain
!   Thompson cloud microphysics scheme.
!   Laura D. Fowler (laura@ucar.edu) / 2017-04-19.
! * added the local variables cosa_p and sina_p needed in call to subrou
!   to that of WRF version 4.0.2.
!   Laura D. Fowler (laura@ucar.edu) / 2019-01-30.
! * reverted the option seaice_albedo_opt = 2 to seaic_albedo_opt = 0 si
!   input of "observed" 2D seaice albedos. In conjunction with this upda
!   albsi from albbck to seaice_albedo_default.
!   Laura D. Fowler (laura@ucar.edu) / 2022-05-10.
! * added the local parameters flag_bep and idiff in the call to subrout
!   that of WRF version 4.4.1.
! * added local flags and variables needed to initialize and run the rev
!   layer scheme from the WRF version 4.4.1.
!   Laura D. Fowler (laura@ucar.edu) / 2023-05-15.
! * added the local variables swddir,swddni,and swddif which are output 
!   to the updated module_sf_noahdrv.F.
!   Laura D. Fowler (laura@ucar.edu) / 2023-04-21.
! * removed the variable f_qv which is not used in any of the ./physics_
!   Laura D. Fowler (laura@ucar.edu) / 2024-02-13.
! * removed the definition of f_qc,f_qr,f_qi,f_qs,f_qg,f_nc,and f_ni as 
!   initialized in mpas_atmphys_init.F (see subroutine init_physics_flag
!   to f_ni.
!   Laura D. Fowler (laura@ucar.edu) / 2024-02-14.
! * added the variable spp_pbl needed in the updated version of the MYNN
!   Laura D. Fowler (laura@ucar.edu) / 2024-02-14.
! * added and modified variables needed to run the MYNN PBL scheme using
!   Laura D. Fowler (laura@ucar.edu) / 2024-02-18.


!=======================================================================
!wrf-variables:these variables are needed to keep calls to different phy
!as in wrf model.
!=======================================================================

 logical:: l_radtlw                   !controls call to longwave radiati
 logical:: l_radtsw                   !controls call to shortwave radiat
 logical:: l_conv                     !controls call to convective param
 logical:: l_camlw                    !controls when to save local CAM L
 logical:: l_diags                    !controls when to calculate physic
 logical:: l_acrain                   !when .true., limit to accumulated
 logical:: l_acradt                   !when .true., limit to lw and sw r
 logical:: l_mp_tables                !when .true., read look-up tables 

 integer,public:: ids,ide,jds,jde,kds,kde
 integer,public:: ims,ime,jms,jme,kms,kme
 integer,public:: its,ite,jts,jte,kts,kte
 integer,public:: iall
 integer,public:: n_microp

 integer,public:: num_months          !number of months                 

 real(kind=RKIND),public:: dt_dyn     !time-step for dynamics
 real(kind=RKIND),public:: dt_microp  !time-step for cloud microphysics 
 real(kind=RKIND),public:: dt_radtlw  !time-step for longwave radiation 
 real(kind=RKIND),public:: dt_radtsw  !time-step for shortwave radiation
 
 real(kind=RKIND),public:: xice_threshold

 real(kind=RKIND),dimension(:,:),allocatable:: &
    area_p             !grid cell area                                  

!... arrays related to surface:
 real(kind=RKIND),dimension(:,:),allocatable:: &
    ht_p,             &!
    psfc_p,           &!surface pressure                                
    ptop_p             !model-top pressure                              

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    fzm_p,            &!weight for interpolation to w points            
    fzp_p              !weight for interpolation to w points            

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
!... arrays related to u- and v-velocities interpolated to theta points:
    u_p,              &!u-velocity interpolated to theta points         
    v_p                !v-velocity interpolated to theta points         
    
!... arrays related to vertical sounding:
 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    zz_p,             &!
    pres_p,           &!pressure                                        
    pi_p,             &!(p_phy/p0)**(r_d/cp)                            
    z_p,              &!height of layer                                 
    zmid_p,           &!height of middle of layer                       
    dz_p,             &!layer thickness                                 
    t_p,              &!temperature                                     
    th_p,             &!potential temperature                           
    al_p,             &!inverse of air density                          
    rho_p,            &!air density                                     
    rh_p               !relative humidity                               

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    qv_p,             &!water vapor mixing ratio                        
    qc_p,             &!cloud water mixing ratio                        
    qr_p,             &!rain mixing ratio                               
    qi_p,             &!cloud ice mixing ratio                          
    qs_p,             &!snow mixing ratio                               
    qg_p               !graupel mixing ratio                            

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    nc_p,             &!cloud water droplet number concentration        
    ni_p,             &!cloud ice crystal number concentration          
    nr_p               !rain drop number concentration                  

!... arrays located at w (vertical velocity) points, or at interface bet
 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    w_p,              &!vertical velocity                               
    pres2_p,          &!pressure                                        
    t2_p               !temperature                                     

!... arrays used for calculating the hydrostatic pressure and exner func
 real(kind=RKIND),dimension(:,:),allocatable:: &
    psfc_hyd_p,       &!surface pressure                                
    psfc_hydd_p        !"dry" surface pressure                          
 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    pres_hyd_p,       &!pressure located at theta levels                
    pres_hydd_p,      &!"dry" pressure located at theta levels          
    pres2_hyd_p,      &!pressure located at w-velocity levels           
    pres2_hydd_p,     &!"dry" pressure located at w-velocity levels     
    znu_hyd_p          !(pres_hyd_p / P0) needed in the Tiedtke convecti

!=======================================================================
!... variables related to ozone climatlogy:
!=======================================================================

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    o3clim_p           !climatological ozone volume mixing ratio        

!=======================================================================
!... variables and arrays related to parameterization of cloud microphys
!    warm_phase: logical that determines if we want to run warm-phase cl
!          If set to false, cold-phase cloud microphysics is active. In 
!          that the ice phase is included (except for the Kessler scheme
!          clouds only.

!=======================================================================

 logical,parameter:: &
    warm_rain = .false.!warm-phase cloud microphysics only (used in WRF)

 logical:: &
    f_qc,             &!parameter set to true to include the cloud water
    f_qr,             &!parameter set to true to include the rain mixing
    f_qi,             &!parameter set to true to include the cloud ice m
    f_qs,             &!parameter set to true to include the snow mixing
    f_qg,             &!parameter set to true to include the graupel mix
    f_qoz              !parameter set to true to include the ozone mixin

 logical:: &
    f_nc,             &!parameter set to true to include the cloud water
    f_ni,             &!parameter set to true to include the cloud ice n
    f_nifa,           &!parameter set to true to include the number conc
    f_nwfa,           &!parameter set to true to include the number conc
    f_nbca             !parameter set to true to include the number conc

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    f_ice,            &!fraction of cloud ice (used in WRF only).
    f_rain             !fraction of rain (used in WRF only).

 real(kind=RKIND),dimension(:,:),allocatable:: &
    rainnc_p,         &!
    rainncv_p,        &!
    snownc_p,         &!
    snowncv_p,        &!
    graupelnc_p,      &!
    graupelncv_p,     &!
    sr_p

 integer:: & 
    has_reqc,         &!
    has_reqi,         &!
    has_reqs

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    rainprod_p,       &!
    evapprod_p,       &!
    recloud_p,        &!
    reice_p,          &!
    resnow_p           !

!... for Thompson cloud microphysics parameterization, including aerosol
 real(kind=RKIND),dimension(:,:),allocatable:: &
    ntc_p,            &!
    muc_p,            &!
    nifa2d_p,         &!surface emission of "ice-friendly" aerosols     
    nwfa2d_p           !surface emission of "water-friendly" aerosols   

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    nifa_p,           &!"ice-friendly" number concentration             
    nwfa_p             !"water-friendly" number concentration           

!=======================================================================
!... variables and arrays related to parameterization of convection:
!=======================================================================
 integer,public:: n_cu
 real(kind=RKIND),public:: dt_cu

 logical,dimension(:,:),allocatable:: &
    cu_act_flag
 real(kind=RKIND),dimension(:,:),allocatable::   &
    rainc_p,          &!
    raincv_p,         &!
    pratec_p           !

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    rthcuten_p,       &!
    rqvcuten_p,       &!
    rqccuten_p,       &!
    rqicuten_p         !

!... kain fritsch specific arrays:
 real(kind=RKIND),dimension(:,:),allocatable::   &
    cubot_p,          &!lowest convective level                         
    cutop_p,          &!highest convective level                        
    nca_p              !counter for cloud relaxation time               
 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    w0avg_p          !

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    rqrcuten_p,       &!
    rqscuten_p         !

!... tiedtke specific arrays:
 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    znu_p              !

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    rucuten_p,        &!
    rvcuten_p          !

!... grell-freitas specific parameters and arrays:
    integer, parameter:: ishallow  = 1 !shallow convection used with gre

 integer,dimension(:,:),allocatable:: &
    k22_shallow_p,    &!
    kbcon_shallow_p,  &!
    ktop_shallow_p,   &!
    kbot_shallow_p,   &!
    ktop_deep_p        !

 real(kind=RKIND),dimension(:,:),allocatable:: &
    xmb_total_p,      &!
    xmb_shallow_p      !

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    rthdynten_p,      &!
    qccu_p,           &!
    qicu_p             !

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    rthraten_p         !

!... grell and tiedkte specific arrays:
 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    rqvdynten_p,      &!
    rqvdynblten_p,    &!
    rthdynblten_p      !

!... ntiedtke specific arrays:
 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    rqvften_p,        &!
    rthften_p          !

!=======================================================================
!... variables and arrays related to parameterization of pbl:
!=======================================================================

 logical,parameter:: &
    flag_bep = .false. !flag to use BEP/BEP+BEM for use in the YSU PBL s
                       !not run urban physics, flag_bep is always set to

 integer,parameter:: &
    idiff = 0          !BEP/BEM+BEM diffusion flag for use in the YSU PB
                       !do not run urban physics, idiff is set to zero.

 integer:: ysu_pblmix

 integer,dimension(:,:),allocatable:: &
    kpbl_p             !index of PBL top                                

 real(kind=RKIND),public:: dt_pbl

 real(kind=RKIND),dimension(:,:),allocatable:: &
    ctopo_p,          &!correction to topography                        
    ctopo2_p,         &!correction to topography 2                      
    hpbl_p,           &!PBL height                                      
    delta_p,          &!
    wstar_p,          &!
    uoce_p,           &!
    voce_p             !

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    exch_p             !exchange coefficient                            

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    rublten_p,        &!tendency of zonal wind due to PBL processes.
    rvblten_p,        &!tendency of meridional wind due to PBL processes
    rthblten_p,       &!tendency of potential temperature due to PBL pro
    rqvblten_p,       &!tendency of water vapor mixing ratio due to PBL 
    rqcblten_p,       &!tendency of cloud water mixing ratio due to PBL 
    rqiblten_p         !tendency of cloud ice mixing ratio due to PBL pr

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    kzh_p,            &!
    kzm_p,            &!
    kzq_p              !

!... MYNN PBL scheme (module_bl_mynn.F):
 integer,parameter:: spp_pbl   = 0          !generate array with random 
 integer,parameter:: icloud_bl = 0          !no coupling of subgrid-scal

 integer,dimension(:,:),allocatable:: &
    kbl_plume_p        !level of highest penetrating plume.

 real(kind=RKIND),dimension(:,:),allocatable:: &
    maxwidthbl_p,     &!max plume width                                 
    maxmfbl_p,        &!maximum mass flux for PBL shallow convection.
    zbl_plume_p        !height of highest penetrating plume             

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    dqke_p,           &!
    qbuoy_p,          &!
    qdiss_p,          &!
    qke_p,            &!
    qkeadv_p,         &!
    qshear_p,         &!
    qwt_p,            &!
    tkepbl_p           !

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    edmfa_p,          &!
    edmfw_p,          &!
    edmfqt_p,         &!
    edmfthl_p,        &!
    edmfent_p,        &!
    edmfqc_p,         &!
    subthl_p,         &!
    subqv_p,          &!
    detthl_p,         &!
    detqv_p,          &!
    qcbl_p,           &!
    qibl_p,           &!
    cldfrabl_p         !

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    rqsblten_p,       &!tendency of snow mixing ratio due to PBL process
    rncblten_p,       &!tendency of cloud liquid water number concentrat
    rniblten_p,       &!tendency of cloud ice number concentration due t
    rnifablten_p,     &!tendency of ice-friendly aerosol number concentr
    rnwfablten_p       !tendency of water-friendly aerosol number concen

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    pattern_spp_pbl    !stochastic forcing for the MYMM PBL and surface 

!=======================================================================
!... variables and arrays related to parameterization of gravity wave dr
!=======================================================================

 real(kind=RKIND),dimension(:,:),allocatable:: &
    cosa_p,           &!cosine of map rotation                          
    sina_p             !sine of map rotation                            

 real(kind=RKIND),dimension(:,:),allocatable:: &
    var2d_p,          &!orographic variance                             
    con_p,            &!orographic convexity                            
    oa1_p,            &!orographic direction asymmetry function         
    oa2_p,            &!orographic direction asymmetry function         
    oa3_p,            &!orographic direction asymmetry function         
    oa4_p,            &!orographic direction asymmetry function         
    ol1_p,            &!orographic direction asymmetry function         
    ol2_p,            &!orographic direction asymmetry function         
    ol3_p,            &!orographic direction asymmetry function         
    ol4_p              !orographic direction asymmetry function         

 real(kind=RKIND),dimension(:,:),allocatable:: &
    dx_p               !mean distance between cell centers              

 real(kind=RKIND),dimension(:,:),allocatable:: &
    dusfcg_p,         &!vertically-integrated gwdo u-stress             
    dvsfcg_p           !vertically-integrated gwdo v -stress            

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    dtaux3d_p,        &!gravity wave drag over orography u-stress       
    dtauy3d_p          !gravity wave drag over orography u-stress       

!... variables for UGWP orographic gravity wave drag:

 real(kind=RKIND),dimension(:,:),allocatable:: &
    var2dls_p,        &!orographic variance (meso-scale orographic varia
    conls_p,          &!orographic convexity (meso-scale orographic vari
    oa1ls_p,          &!orographic direction asymmetry function (meso-sc
    oa2ls_p,          &!orographic direction asymmetry function (meso-sc
    oa3ls_p,          &!orographic direction asymmetry function (meso-sc
    oa4ls_p,          &!orographic direction asymmetry function (meso-sc
    ol1ls_p,          &!orographic direction asymmetry function (meso-sc
    ol2ls_p,          &!orographic direction asymmetry function (meso-sc
    ol3ls_p,          &!orographic direction asymmetry function (meso-sc
    ol4ls_p,          &!orographic direction asymmetry function (meso-sc
    var2dss_p,        &!orographic variance (small-scale orographic vari
    conss_p,          &!orographic convexity (small-scale orographic var
    oa1ss_p,          &!orographic direction asymmetry function (small-s
    oa2ss_p,          &!orographic direction asymmetry function (small-s
    oa3ss_p,          &!orographic direction asymmetry function (small-s
    oa4ss_p,          &!orographic direction asymmetry function (small-s
    ol1ss_p,          &!orographic direction asymmetry function (small-s
    ol2ss_p,          &!orographic direction asymmetry function (small-s
    ol3ss_p,          &!orographic direction asymmetry function (small-s
    ol4ss_p            !orographic direction asymmetry function (small-s

 real(kind=RKIND),dimension(:,:),allocatable:: &
    dusfc_ls_p,       &!vertically-integrated mesoscale orog gravity wav
    dvsfc_ls_p,       &!vertically-integrated mesoscale orog gravity wav
    dusfc_bl_p,       &!vertically-integrated orog blocking drag u-stres
    dvsfc_bl_p,       &!vertically-integrated orog blocking drag v-stres
    dusfc_ss_p,       &!vertically-integrated small-scale orog gravity w
    dvsfc_ss_p,       &!vertically-integrated small-scale orog gravity w
    dusfc_fd_p,       &!vertically-integrated turb orog form drag u-stre
    dvsfc_fd_p         !vertically-integrated turb orog form drag v-stre

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    dtaux3d_ls_p,     &!mesoscale orog gravity wave drag u-tendency     
    dtauy3d_ls_p,     &!mesoscale orog gravity wave drag v-tendency     
    dtaux3d_bl_p,     &!orog blocking drag u-tendency u-tendency        
    dtauy3d_bl_p,     &!orog blocking drag u-tendency v-tendency        
    dtaux3d_ss_p,     &!small-scale orog gravity wave drag u-tendency   
    dtauy3d_ss_p,     &!small-scale orog gravity wave drag v-tendency   
    dtaux3d_fd_p,     &!turb orog form drag u-tendency                  
    dtauy3d_fd_p       !turb orog form drag u-tendency                  

!... variables for UGWP non-stationary gravity wave (NGW) drag:

 integer,dimension(:,:),allocatable:: &
    jindx1_tau_p,     &!lower latitude index of NGW momentum flux for in
    jindx2_tau_p       !upper latitude index of NGW momentum flux for in

 real(kind=RKIND),dimension(:,:),allocatable:: &
    ddy_j1tau_p,      &!latitude interpolation weight complement for NGW
    ddy_j2tau_p        !latitude interpolation weight for NGW momentum f

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    dudt_ngw_p,       &!u-momentum tendency due to non-stationary gravit
    dvdt_ngw_p,       &!v-momentum tendency due to non-stationary gravit
    dtdt_ngw_p         !temperature tendency due to non-stationary gravi

!=======================================================================
!... variables and arrays related to parameterization of surface layer:
!=======================================================================

 real(kind=RKIND),dimension(:,:),allocatable:: &
    br_p,             &!bulk richardson number                          
    cd_p,             &!momentum exchange coeff at 10 meters            
    cda_p,            &!momentum exchange coeff at the lowest model leve
    cpm_p,            &!
    chs_p,            &!
    chs2_p,           &!
    ck_p,             &!enthalpy exchange coeff at 10 meters            
    cka_p,            &!enthalpy exchange coeff at the lowest model leve
    cqs2_p,           &!
    gz1oz0_p,         &!log of z1 over z0                               
    flhc_p,           &!exchange coefficient for heat                   
    flqc_p,           &!exchange coefficient for moisture               
    hfx_p,            &!upward heat flux at the surface                 
    lh_p,             &!latent heat flux at the surface                 
    mavail_p,         &!surface moisture availability                   
    mol_p,            &!T* in similarity theory                         
    pblh_p,           &!PBL height                                      
    psih_p,           &!similarity theory for heat                      
    psim_p,           &!similarity theory for momentum                  
    q2_p,             &!specific humidity at 2m                         
    qfx_p,            &!upward moisture flux at the surface             
    qgh_p,            &!
    qsfc_p,           &!specific humidity at lower boundary             
    regime_p,         &!flag indicating PBL regime (stable_p,unstable_p,
    rmol_p,           &!1 / Monin Ob length                             
    t2m_p,            &!temperature at 2m                               
    th2m_p,           &!potential temperature at 2m                     
    u10_p,            &!u at 10 m                                       
    ust_p,            &!u* in similarity theory                         
    ustm_p,           &!u* in similarity theory       without vconv corr
    v10_p,            &!v at 10 m                                       
    wspd_p,           &!wind speed                                      
    znt_p,            &!time-varying roughness length                   
    zol_p              !

!... arrays only in monin_obukohv (module_sf_sfclay.F):
 real(kind=RKIND),dimension(:,:),allocatable:: &
    fh_p,             &!integrated stability function for heat          
    fm_p               !integrated stability function for momentum      

!... variables and arrays only in the revised version of monin_obukhov (
!    shallow water roughness scheme:
 integer,parameter:: &
    bathymetry_flag = 0!this flag is set to 1 if input bathymetry data i
                       !in MPAS and therefore set to 0 by default.
 integer,parameter:: &
    shalwater_flag  = 0!this flag is set to 1 to run the shallow water r
                       !available in MPAS and therefore set to 0 by defa
 integer,parameter:: &
    lakemodel_flag  = 0!this flag is set to 1 to run the lake model phys
                       !and therefore set to 0 by default.

 real(kind=RKIND),parameter:: &
    shalwater_depth = 0!constant shallow water depth needed to run the s

 real(kind=RKIND),dimension(:,:),allocatable:: &
    waterdepth_p,     &!depth of water needed to run the shallow water r
    lakedepth_p,      &!depth of lakes needed to run the lake model phys
    lakemask_p         !mask needed to detect the location of lakes to r

!... arrays only in mynn surface layer scheme (module_sf_mynn.F):
 real(kind=RKIND),dimension(:,:),allocatable:: &
    ch_p,             &!surface exchange coeff for heat                 
    qcg_p              !cloud water mixing ratio at the ground surface  

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    cov_p,            &!liquid water-liquid water potential temperature 
    qsq_p,            &!liquid water variance                           
    tsq_p,            &!liquid water potential temperature variance     
    sh3d_p,           &!stability function for heat                     
    sm3d_p,           &!stability function for moisture                 
    elpbl_p            !length scale from PBL                           

!=======================================================================
!... variables and arrays related to parameterization of seaice:
!... the options set for seaice_albedo_opt, seaice_thickness_opt, and se
!    since they are the only ones currently available.
!=======================================================================

 integer,parameter:: &
    seaice_albedo_opt    = 0           !option to set albedo over sea ic
                                       !0 = seaice albedo is constant se
                                       !1 = seaice albedo is f(Tair,Tski
                                       !2 = seaice albedo is read in fro
 integer,parameter:: &
    seaice_thickness_opt = 0           !option for treating seaice thick
                                       !0 = seaice thickness is constant
                                       !1 = seaice_thickness is read in 
 integer,parameter:: &
    seaice_snowdepth_opt = 0           !option for treating snow depth o
                                       !0=snow depth is bounded by seaic

 real(kind=RKIND),parameter:: &
    seaice_albedo_default     = 0.65 ,&!default value of seaice albedo f
    seaice_thickness_default  = 3.0,  &!default value of seaice thicknes
    seaice_snowdepth_max      = 1.e10,&!maximum allowed accumulation of 
    seaice_snowdepth_min      = 0.001  !minimum snow depth (m) on sea ic

 real(kind=RKIND),dimension(:,:),allocatable:: &
    albsi_p,          &!surface albedo over seaice                      
    snowsi_p,         &!snow depth over seaice                          
    icedepth_p         !seaice thickness                                

!=======================================================================
!... variables and arrays related to the calculation of the optical prop
!    of aerosols included in MPAS are the "water-friendly" and "ice-frie
!    cloud microphysics scheme.
!=======================================================================

 integer,parameter:: taer_aod550_opt = 2!input option for nwfa, nifa opt
 integer,parameter:: taer_angexp_opt = 3!input option for nwfa, nifa aer
 integer,parameter:: taer_ssa_opt    = 3!input option for nwfa, nifa aer
 integer,parameter:: taer_asy_opt    = 3!input option for nwfa, nifa aer

 integer:: aer_opt                      !=[0,3]  : 0 for no aerosols, 3 
 integer,dimension(:,:),allocatable:: &
                     taer_type_p        !=[1,2,3]: 1 for rural, 2 is urb
                                        !aer_type is initialized as a fu
                                        !oceans.

 real(kind=RKIND),parameter:: aer_aod550_val = 0.12
 real(kind=RKIND),parameter:: aer_angexp_val = 1.3
 real(kind=RKIND),parameter:: aer_ssa_val    = 0.85
 real(kind=RKIND),parameter:: aer_asy_val    = 0.9

 real(kind=RKIND),dimension(:,:),allocatable  ::   taod5502d_p!total aer
 real(kind=RKIND),dimension(:,:,:),allocatable::   taod5503d_p!aerosol o

 real(kind=RKIND),dimension(:,:,:,:),allocatable:: tauaer_p   !aerosol o
 real(kind=RKIND),dimension(:,:,:,:),allocatable:: ssaaer_p   !aerosol s
 real(kind=RKIND),dimension(:,:,:,:),allocatable:: asyaer_p   !aerosol a

!=======================================================================
!... variables and arrays related to parameterization of short-wave radi
!=======================================================================

 real(kind=RKIND):: &
    declin,           &!solar declination                               
    solcon             !solar constant                                  

 real(kind=RKIND),dimension(:,:),allocatable:: &
    coszr_p,          &!cosine of the solar zenith angle                
    gsw_p,            &!net shortwave flux at surface                   
    swcf_p,           &!shortwave cloud forcing at top-of-atmosphere    
    swdnb_p,          &!all-sky downwelling shortwave flux at bottom-of-
    swdnbc_p,         &!clear-sky downwelling shortwave flux at bottom-o
    swdnt_p,          &!all-sky downwelling shortwave flux at top-of-atm
    swdntc_p,         &!clear-sky downwelling shortwave flux at top-of-a
    swupb_p,          &!all-sky upwelling shortwave flux at bottom-of-at
    swupbc_p,         &!clear-sky upwelling shortwave flux at bottom-of-
    swupt_p,          &!all-sky upwelling shortwave flux at top-of-atmos
    swuptc_p           !clear-sky upwelling shortwave flux at top-of-atm

 real(kind=RKIND),dimension(:,:),allocatable:: &
    swvisdir_p,       &!visible direct downward flux                    
    swvisdif_p,       &!visible diffuse downward flux                   
    swnirdir_p,       &!near-IR direct downward flux                    
    swnirdif_p         !near-IR diffuse downward flux                   

 real(kind=RKIND),dimension(:,:),allocatable:: &
    swddir_p,         &!
    swddni_p,         &!
    swddif_p           !

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    swdnflx_p,        &!
    swdnflxc_p,       &!
    swupflx_p,        &!
    swupflxc_p         !

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    rthratensw_p       !uncoupled theta tendency due to shortwave radiat

!=======================================================================
!... variables and arrays related to parameterization of long-wave radia
!=======================================================================

 integer,dimension(:,:),allocatable:: &
    nlrad_p            !number of layers added above the model top      
 real(kind=RKIND),dimension(:,:),allocatable:: &
    plrad_p            !pressure at model_top                           

 real(kind=RKIND),dimension(:,:),allocatable:: &
    glw_p,            &!net longwave flux at surface                    
    lwcf_p,           &!longwave cloud forcing at top-of-atmosphere     
    lwdnb_p,          &!all-sky downwelling longwave flux at bottom-of-a
    lwdnbc_p,         &!clear-sky downwelling longwave flux at bottom-of
    lwdnt_p,          &!all-sky downwelling longwave flux at top-of-atmo
    lwdntc_p,         &!clear-sky downwelling longwave flux at top-of-at
    lwupb_p,          &!all-sky upwelling longwave flux at bottom-of-atm
    lwupbc_p,         &!clear-sky upwelling longwave flux at bottom-of-a
    lwupt_p,          &!all-sky upwelling longwave flux at top-of-atmosp
    lwuptc_p,         &!clear-sky upwelling longwave flux at top-of-atmo
    olrtoa_p           !outgoing longwave radiation at top-of-the-atmosp

  real(kind=RKIND),dimension(:,:,:),allocatable:: &
    lwdnflx_p,        &!
    lwdnflxc_p,       &!
    lwupflx_p,        &!
    lwupflxc_p         !

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    rthratenlw_p,     &!uncoupled theta tendency due to longwave radiati
    rrecloud_p,       &!effective radius for cloud water calculated in r
    rreice_p,         &!effective radius for cloud ice calculated in rrm
    rresnow_p         !effective radius for snow calculated in rrtmg_lwr

!=======================================================================
!... variables and arrays related to parameterization of long- and short
!    only by the "CAM" radiation codes:
!=======================================================================

 logical:: doabsems

 integer:: cam_abs_dim1
 integer:: cam_abs_dim2
 integer:: num_moist
 integer:: num_aerosols
 integer:: num_aerlevels
 integer:: num_oznlevels

 real(kind=RKIND),dimension(:),allocatable:: &
    pin_p,            &!pressure levels for ozone concentration         
    m_hybi_p           !hybrid levels for aerosols                      

 real(kind=RKIND),dimension(:,:),allocatable:: &
    m_psn_p,          &!
    m_psp_p            !

 real(kind=RKIND),dimension(:,:,:,:),allocatable:: &
    aerosolcn_p,      &!
    aerosolcp_p        !

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    emstot_p,         &!total emissivity                                
    cemiss_p,         &!cloud emissivity for ISCCP                      
    taucldc_p,        &!cloud water optical depth for ISCCP             
    taucldi_p          !cloud ice optical depth for ISCCP               

 real(kind=RKIND),dimension(:,:,:,:),allocatable:: &
    abstot_p,         &!total layer absorptivity                        
    absnxt_p,         &!total nearest layer absorptivity                
    ozmixm_p           !ozone mixing ratio.

!=======================================================================
!.. variables and arrays related to cloudiness:
!=======================================================================

 integer,parameter:: &
    icloud= 1          !used in WRF only.

 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    cldfrac_p,        &!cloud fraction                                  
    qvrad_p,          &!water vapor mixing ratio local to cloudiness and
    qcrad_p,          &!cloud liquid water mixing ratio local to cloudin
    qirad_p,          &!cloud ice mixing ratio local to cloudiness and r
    qsrad_p            !snow mixing ratio local to cloudiness and radiat

!=======================================================================
!.. variables and arrays related to land-surface parameterization:
!=======================================================================

 logical,parameter:: &
    ua_phys = .false.  !option to activate UA Noah changes: a different 
                       !scheme. That option is not currently implemented

 integer,parameter:: &
    opt_thcnd = 1      !option to treat thermal conductivity in NoahLSM 
                       != 1, original (default).
                       != 2, McCumber and Pielke for silt loam and sandy

 integer,parameter:: &
    fasdas = 0         !for WRF surface data assimilation system (not us

 integer,parameter:: &
    nurb = 1           !generic dimension for all dimensions needed to r

 integer,public:: &
    sf_surface_physics !used to define the land surface scheme by a numb
                       !is only needed in module_ra_rrtmg_sw.F to define
                       !albedos as functions of the land surface scheme.

 integer,public:: &
    num_soils          !number of soil layers                           
    
 integer,dimension(:,:),allocatable:: &
    isltyp_p,         &!dominant soil type category                     
    ivgtyp_p           !dominant vegetation category                    

 real(kind=RKIND),dimension(:),allocatable:: &
    dzs_p              !thickness of soil layers                        
 real(kind=RKIND),dimension(:,:,:),allocatable:: &
    smcrel_p,         &!soil moisture threshold below which transpiratio
    sh2o_p,           &!unfrozen soil moisture content                  
    smois_p,          &!soil moisture                                   
    tslb_p             !soil temperature                                

 real(kind=RKIND),dimension(:,:),allocatable:: &
    acsnom_p,         &!accumulated melted snow                         
    acsnow_p,         &!accumulated snow                                
    canwat_p,         &!canopy water                                    
    chklowq_p,        &!surface saturation flag                         
    grdflx_p,         &!ground heat flux                                
    lai_p,            &!leaf area index                                 
    noahres_p,        &!residual of the noah land-surface scheme energy 
    potevp_p,         &!potential evaporation                           
    qz0_p,            &!specific humidity at znt                        
    rainbl_p,         &!
    sfcrunoff_p,      &!surface runoff                                  
    shdmin_p,         &!minimum areal fractional coverage of annual gree
    shdmax_p,         &!maximum areal fractional coverage of annual gree
    smstav_p,         &!moisture availability                           
    smstot_p,         &!total moisture                                  
    snopcx_p,         &!snow phase change heat flux                     
    snotime_p,        &!
    snowc_p,          &!snow water equivalent                           
    snowh_p,          &!physical snow depth                             
    swdown_p,         &!downward shortwave flux at the surface          
    udrunoff_p,       &!sub-surface runoff                              
    tmn_p,            &!soil temperature at lower boundary              
    vegfra_p,         &!vegetation fraction                             
    z0_p               !background roughness length                     

 real(kind=RKIND),dimension(:,:),allocatable:: &
    alswvisdir_p,     &!direct-beam surface albedo in visible spectrum  
    alswvisdif_p,     &!diffuse-beam surface albedo in visible spectrum 
    alswnirdir_p,     &!direct-beam surface albedo in near-IR spectrum  
    alswnirdif_p       !diffuse-beam surface albedo in near-IR spectrum 

!.. arrays needed to run UA Noah changes (different snow-cover physics):
 real(kind=RKIND),dimension(:,:),allocatable:: &
    flxsnow_p,        &!energy added to sensible heat flux when ua_phys=
    fvbsnow_p,        &!fraction of vegetation with snow beneath when ua
    fbursnow_p,       &!fraction of canopy buried when ua_phys=true     
    fgsnsnow_p         !fraction of ground snow cover when ua_phys=true 

!.. arrays needed in the argument list in the call to the Noah LSM urban
!.. are initialized to zero since we do not run an urban model:
 integer,dimension(:,:),allocatable:: &
    utype_urb_p        !urban type                                      

 real(kind=RKIND),dimension(:,:),allocatable:: &
    frc_urb_p,        &!urban fraction                                  
    ust_urb_p          !urban u* in similarity theory                   

!=======================================================================
!.. variables and arrays related to the Noahmp land-surface parameteriza
!=======================================================================

 type(NoahmpIO_type):: mpas_noahmp

!=======================================================================
!.. variables and arrays related to surface characteristics:
!=======================================================================

 real(kind=RKIND),dimension(:,:),allocatable:: &
    xlat_p,           &!longitude, west is negative                     
    xlon_p             !latitude, south is negative                     

 real(kind=RKIND),dimension(:,:),allocatable:: &
    sfc_albedo_p,     &!surface albedo                                  
    sfc_albbck_p,     &!surface background albedo                       
    sfc_emibck_p,     &!land surface background emissivity              
    sfc_emiss_p,      &!land surface emissivity                         
    snoalb_p,         &!annual max snow albedo                          
    snow_p,           &!snow water equivalent                           
    tsk_p,            &!surface-skin temperature                        
    sst_p,            &!sea-surface temperature                         
    xice_p,           &!ice mask                                        
    xland_p            !land mask    (1 for land; 2 for water)          

!=======================================================================
!.. variables needed for the surface layer scheme and land surface schem
!   is set to true. the arrays below have the same definition as the cor
!=======================================================================

 real(kind=RKIND),dimension(:,:),allocatable:: br_sea,ch_sea,chs_sea,chs
                                flhc_sea,flqc_sea,gz1oz0_sea,hfx_sea,lh_
                                psih_sea,psim_sea,fh_sea,fm_sea,qfx_sea,
                                rmol_sea,ust_sea,wspd_sea,znt_sea,zol_se
 real(kind=RKIND),dimension(:,:),allocatable:: t2m_sea,th2m_sea,q2_sea,u
 real(kind=RKIND),dimension(:,:),allocatable:: cd_sea,cda_sea,ck_sea,cka

 real(kind=RKIND),dimension(:,:),allocatable:: regime_hold
 real(kind=RKIND),dimension(:,:),allocatable:: tsk_ice


 contains


!=======================================================================
 subroutine atmphys_vars_init()
!=======================================================================
!dummy subroutine that does not do anything.

 end subroutine atmphys_vars_init

!=======================================================================
 end module mpas_atmphys_vars
!=======================================================================
