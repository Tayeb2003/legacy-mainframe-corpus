! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!
!
! The main program unit of the Turbulence Kinetic Energy - Scalar Variance (TKESV)
! turbulence parameterization scheme.
!
! The TKESV scheme is formulated in terms of two scalars that are approximately conserved
! for phase changes in the absence of precipitation. These are
! the total water specific humidity and the liquid water potential temperature.
! The scheme carries prognostic transport equations
! (including the time-rate-of-change and the third-order turbulent transport terms)
! for the turbulence kinetic energy (TKE), the liquid water potential temperature variance,
! the total water specific humidity variance, and the temperature-humidity covariance.
! The other second-order moments, viz., the Reynolds stress and the scalar fluxes,
! are determined through the algebraic diagnostic expressions.
!
! A baseline version of the TKESV scheme, referred to as TKESV-Bas,
! is currently implemented into ICON.
! TKESV-Bas utilizes the following parameterization (closure) assumptions.
! The third-order turbulent transport terms
! (divergence of the velocity-velocity, pressure-velocity, and velocity-scalar triple correlations)
! in the TKE, scalar-variance, and scalar-covariance
! equations are parameterized through the down-gradient approximations. The dissipation terms
! are parameterized through the relaxation approximations in terms of dissipation time scales.
! Parameterizations of the pressure-scrambling terms in the Reynolds-stress and scalar-flux
! equations include the Rotta-type return-to-isotropy formulations of the slow contributions
! and the linear (in the second-order moments involved) formulations of the rapid contributions.
! The ensuing "stability functions", that are known to reveal pathological behaviour over
! a certain range of their governing parameters (e.g., mean velocity shear and mean scalar
! gradient), are regularized in a physically plausible way.
! The resulting formulations of the Reynolds stress components and the scalar fluxes
! are well-behaved over the entire parameter space,
! provided a stability-dependent formulation of the length/time scale is used.
! The various time scales, viz., the dissipation time scales
! in the TKE, scalar-variance, and scalar-covariance equations
! and the return-to-isotropy time scales in the Reynolds-stress and scalar-flux equations,
! are set proportional to each other and
! are expressed in terms of the turbulence length scale and the TKE.
! An algebraic formulation that accounts for the effect of static stability
! is used to determine the turbulence length scale.
! Alternatively, a non-local formulation of the turbulence length scale may be used
! (this is actually a recommended option).
! A statistical cloud scheme is used to parameterize the effect of latent heat release/consumption
! on the buoyancy production/destruction of the Reynolds stress and scalar fluxes.
! A quasi-Gaussian cloud scheme or a scheme that interpolates between
! the quasi-Gaussian and the exponential formulations is used.
! The exponential formulation accounts, in a very approximate way,
! for the skewness of temperature and humidity fields.
! Lower boundary conditions for the scalar (co)variances
! account for heterogeneity of the underlying surface and
! are consistent with the tile approach.
!
! In the future (as TKESV-Bas is comprehensively tested),
! an extended version of the scheme, TKESV-Ext, may be used.
! TKESV-Ext incorporates a number of advanced features, including
! improved formulations of the pressure-scrambling terms and of the third-order transport terms.
! One more advanced option is a statistical cloud scheme
! based on a three-parameter double-Gaussian PDF of the so-called s-variable
! that accounts for the combined effect of humidity and temperature fluctuations.
! The double-Gaussian scheme is capable of more realistically describing cumulus
! regimes (enhanced mixing due to clouds in spite of low fractional cloud cover) and is
! a more attractive option. This option requires, however,
! that the skewness of s-variable be predicted (using a transport equation
! for the s-variable triple correlation) or diagnosed.
!
! A detailed description of the TKESV scheme is given in
!
! Mironov, D. V., and E. E. Machulskaya, 2017:
! A turbulence kinetic energy - scalar variance turbulence parameterization scheme.
! COSMO Technical Report, No. 30, 55 pp.
! doi: 10.5676/DWD_pub/nwv/cosmo-tr_30
! (available from www.cosmo-model.org)
!
! An analysis of the so-called stability functions is given in
!
! Machulskaya, E., and D. V. Mironov, 2020:
! The stability functions and realizability
! of the Turbulent Kinetic Energy - Scalar Variance closure
! for moist atmospheric boundary-layer turbulence.
! Boundary-Layer Meteorol., 176, 197-228.
! doi: 10.1007/s10546-020-00528-7
!
! Surface boundary conditions for the scalar (co)variances
! that are consistent with the tile approach are considered in
!
! Machulskaya, E., and D. Mironov, 2018:
! Boundary conditions for scalar (co)variances over heterogeneous surfaces.
! Boundary-Layer Meteorol., 169, 139-150.
! doi: 10.1007/s10546-018-0354-6
!
! The implementation of (the earlier version of) the TKESV scheme
! into a limited-area NWP model COSMO is briefly described in
!
! Machulskaya, E., and D. Mironov, 2013:
! Implementation of TKE - Scalar Variance mixing scheme into COSMO.
! COSMO Newsletter, No. 13, 25-33.
! (available from www.cosmo-model.org)
!
!

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

! Lines marked with "!_nu" are not used in the "standard" TKESV configuration.
! Those lines describe viable options in terms of model physics
! and may be activated by a user.

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

MODULE mo_turb_tkesv

!===================================================================================================

! USE statements

USE mo_kind, ONLY : &
 &  vp            , & !< KIND-type parameter for real variables
 &  wp                !< KIND-type parameter for real variables

USE mo_exception, ONLY : &
 &  finish                  !< external procedure, finishes model run and reports the reason

USE mo_physical_constants, ONLY : &
!_nu &  tmelt                       , & !< Fresh-water freezing point [K]
 &  grav                        , & !< Av. gravitational acceleration [m s^{-2}]
 &  cpd                         , & !< Specific heat at constant pressure [J kg^{-1} K^{-1}]
 &  rd                          , & !< Gas constant for dry air [J kg^{-1} K^{-1}]
 &  vtmpc1                      , & !< (rv/rd)-1 [-]
 &  rd_o_cpd                    , & !< rd/cpd [-]
 &  alvdcp                      , & !< alv/cpd [K]
 &  p0ref                           !< Reference pressure for Exner function [Pa]

USE mo_thdyn_functions, ONLY : &
 &  sat_pres_water           , & !< External function, computes saturation vapour pressure
                                 !< over water as function of temperature [Pa]
!_nu &  sat_pres_ice             , & !< External function, computes saturation vapour pressure
!_nu                                 !< over ice as function of temperature [Pa]
 &  spec_humi                , & !< External function, computes specific humidity as function
                                 !< of water vapour pressure and air pressure [-]
 &  dqsatdT                      !< External function, computes partial derivative with
                                 !< respect to the temperature of the specific humidity at
                                 !< saturation vapour pressure over water [K^{-1}]

! Minimum diffusion coefficients
USE mo_turbdiff_config, ONLY : &
 &  tkhmin                   , & !< Minimum diffusion coefficient for heat (and for other scalars) [m^{2} s^{-1}]
 &  tkmmin                   , & !< Minimum diffusion coefficient for momentum [m^{2} s^{-1}]
 &  tkhmin_strat             , & !< Additional minimum diffusion coefficient for heat for stratosphere [m^{2} s^{-1}]
 &  tkmmin_strat                 !< Additional minimum diffusion coefficient for momentum for stratosphere [m^{2} s^{-1}]

! Configuration switches and disposable constants and parameters of the TKESV scheme
! (see 'mo_data_tkesv' for details)

! Configuration switches, disposable parameters
USE mo_data_tkesv, ONLY : &
 &  l_tkesv             , & !< Configuration switch (full-fledged TKESV scheme used)
 &  l_sflight           , & !< Configuration switch (stability functions of TKESVlight are used)
 &  l_qtprog            , & !< Configuration switch (prognostic equation for 'q_t' used)
 &  l_tclsflx           , & !< Configuration switch (TCL constraints in the scalar-flux equations)
 &  l_tkmintro          , & !< Configuration switch (minimum diffusion coeffecients for the troposphere are used)
 &  l_tkminstr          , & !< Configuration switch (minimum diffusion coeffecients for the stratosphere are used)
 &  l_tkeshshr          , & !< Configuration switch (TKE source due to horizontal velocity shear is used)
 &  l_tkessso           , & !< Configuration switch (TKE source due to SSO effects is used)
 &  l_timesmth_var      , & !< Configuration switch (TKE and scalar (co)varainces are smoothed in time)
 &  l_tvm_sfcflx        , & !< Configuration switch (surface-layer transfer velocity for mean wind, 'tvm',
                            !< is computed using input value of the surface momentum flux)
 &  ftimesmth_var       , & !< Time smoothing factor for TKE and scalar (co)variances [-]
 &  flim_tvm_sfcflx     , & !< Limiting factor for surface-layer transfer velocity 'tvm' [-]
 &  k_st                    !< Index of vertical level above which turbulent mixing is ignored [-]

! Identifiers and configuration switches of length/time scale and cloud parameterizations
USE mo_data_tkesv, ONLY :                         &
 &  iBlackadar, iBlackadarN, iNonLocal          , & !< Identifiers of various length-scale parameterizations
 &  i_lengthtype                                , & !< Configuration switch (type of length-scale parameterization)
 &  iGauss, iCuijpers, iBechtold, iDoubleGauss  , & !< Identifiers of various cloud parameterizations
 &  i_sgscld                                        !< Configuration switch (type of cloud parameterization)

! Implicitness factors
USE mo_data_tkesv, ONLY : &
 &  impl_tke            , &  !< Implicitness factor for TKE [-]
 &  impl_sv             , &  !< Implicitness factor for scalar (co)variances [-]
 &  impl_meansclr       , &  !< Implicitness factor for mean scalar quantities [-]
 &  impl_meanwind            !< Implicitness factor for components of mean wind [-]

! Disposable constants and parameters in cloud parameterizations
USE mo_data_tkesv, ONLY :      &
 ! Quasi-Gaussian cloud scheme
 &  clc_diag => clc_diag_ts  , & !< Cloud cover at grid-scale saturation [-]
 &  q_crit   => q_crit_ts    , & !< Critical value of normalized undersaturation [-]
 &  q_max    => q_max_ts     , & !< Critical value of normalized oversaturation [-]
 ! Quasi-Gaussian scheme with exponential-tail formulation at grid-scale undersaturation
 &  q_crit_exp => q_crit_exp_ts  , & !< Critical value of normalized undersaturation [-]
 ! Naumann et al. (2013) double-Gaussian cloud scheme
 &  alpha_cld => alpha_cld_ts      , & !< [-]
 &  gamma1    => gamma1_ts         , & !< [-]
 &  gamma2    => gamma2_ts         , & !< [-]
 &  gamma3    => gamma3_ts         , & !< [-]
 &  c_minf    => c_minf_ts         , & !< [-]
 &  c_pinf    => c_pinf_ts         , & !< [-]
 &  c_m0      => c_m0_ts           , & !< [-]
 &  c_p0      => c_p0_ts           , & !< [-]
 &  pow1      => pow1_ts           , & !< [-]
 &  pow2      => pow2_ts               !< [-]

! Constants in the length/time scale parameterizations
USE mo_data_tkesv, ONLY : &
 &  akt   => ckappa_ts  , & !< Von Karman constant [-]
 &  l_inf => linfty_ts  , & !< Maximum value of the length scale in the Blackadar-type formulations [m]
 &  lz0flag             , & !< Flag used in the length-scale formulations [-]
                            !< (distance from the surface is increased by the value of 'z_0')
 &  c_n   => clbuo_ts   , & !< Constant in the formulation of the buoyancy length scale [-]
 &  crtau_ts                !< Dissipation time scale ratio (tau_ss/tau_eps) [-]

! Constants in the diffusion and pressure-scrambling parameterizations
USE mo_data_tkesv, ONLY :          &
 &  c_e   => ctkedif_ts          , & !< Constant in the diffusion term in the TKE equation [-]
 &  c_eps => ctkediss_ts         , & !< Constant in the dissipation term in the TKE equation [-]
 &  c_eps_ssl => ctkedissssl_ts  , & !< Constant in the dissipation term in the TKE equation [-]
 &  c_t2  => cttdif_ts           , & !< Constant in the diffusion term in the scalar (co)variance equations [-]
 &  Ctt => cptrio_ts             , & !< Constant in the pressure-scrambling terms in the
                                     !< scalar-flux equations, return-to-isotropy part [-]
 &  Cbt => cptbu_ts                  !< Constant in the pressure-scrambling terms in the
                                     !< scalar-flux equations, buoyancy part [-]

! Various small/large numbers (limiters)
USE mo_data_tkesv, ONLY : &
 &  csmall_ce           , & !< Small number used to solve cubic equation [-]
 &  small => csmall_ts  , & !< Small number used at various places in the code [-]
 &  tkemin_ts           , & !< Minimum value of TKE [m^{2} s^{-2}]
 &  tkemax_ts           , & !< Maximum value of TKE [m^{2} s^{-2}]
 &  ttvarmax_ts         , & !< Maximum value of temperature variance [K^{2}}]
 &  ctlmin_ts           , & !< Minimum value of the sum of t_l-t_v and q_t-t_v covariances [K^{2}]
 &  tau_ri_ref          , & !< Reference value of return-to-isotropy time scale [s]
 &  Ri_freeconv         , & !< Threshold value of Ri used to compute stability functions in shear free convection [-]
 &  lrg_stbfnc3p0       , & !< Threshold used to clip TKESV stability functions [-]
 &  lrg_sfreg3p0        , & !< Threshold used to decide as to regularization of TKESV stability functions [-]
 &  lrg_stbfnc2p5           !< Threshold used to clip stability functions of the level 2.5 scheme [-]

! Constants in ad hoc approximatios
USE mo_data_tkesv, ONLY : &
 ! Constant in the "ATAN" approximation meant to account
 ! for turbulence anisotropy in stably stratified layers
!_nu &  csslani_slope_ts    , & !< in terms of temperature gradient, slope [-]
!_nu &  csslani_shift_ts    , & !< in terms of temperature gradient, shift [-]
 &  tclRI_slope_ts      , & !< in terms of Ri, slope [-]
 &  tclRI_shift_ts      , & !< in terms of Ri, slope [-]
 &  tclN2tau2_slope_ts  , & !< in terms of N2tau2, slope [-]
 &  tclN2tau2_shift_ts      !< in terms of N2tau2, slope [-]

! Configuration parameters of initialization routines and TKESVlight
USE mo_data_tkesv, ONLY : &
 &  niter_init_alg      , & !< Number of iterations performed to initialize TKE and scalar (co)variances
                            !< using algebraic formulations
 &  niter_init_dif      , & !< Number of iterations performed to initialize TKE and scalar (co)variances
                            !< using diffusion equations
 &  niter_tke2              !< Number of interations used to compute TKE of the level 2.p scheme

! Derived constants in the expressions for full-fledged stability functions
USE mo_data_tkesv, ONLY :     &
 &  Ct1    => Ct1_ts        , & !< Derived constant [-]
 &  Ct2    => Ct2_ts        , & !< Derived constant [-]
 &  Cu1    => Cu1_ts        , & !< Derived constant [-]
 &  Cu2    => Cu2_ts        , & !< Derived constant [-]
 &  Cu3    => Cu3_ts        , & !< Derived constant [-]
 &  Cu4    => Cu4_ts        , & !< Derived constant [-]
 &  Ft     => Ft_ts         , & !< Derived constant [-]
 &  Fu     => Fu_ts         , & !< Derived constant [-]
 &  C1     => C1_ts         , & !< Derived constant [-]
 &  C2     => C2_ts         , & !< Derived constant [-]
 &  D      => D_ts          , & !< Derived constant [-]
 &  H1     => H1_ts         , & !< Derived constant [-]
 &  H2     => H2_ts         , & !< Derived constant [-]
 &  c_u    => cmsfs1_ts     , & !> Derived constant [-]
 &  c_t    => cssfrio_ts    , & !> Derived constant [-]
 &  c_th_b => cssfngbu_ts       !> Derived constant [-]

! Derived constants used to compute equilibrium TKE of the level 2.p scheme and
! stability functions within the framework of the light version of the TKESV scheme
USE mo_data_tkesv, ONLY : &
 &  c1_lt               , & !< [-]
 &  c2_lt               , & !< [-]
 &  cu_lt               , & !< [-]
 &  cb_lt               , & !< [-]
 &  cs1_lt              , & !< [-]
 &  cs2_lt              , & !< [-]
 &  cl4S2N2_lt          , & !< [-]
 &  cl4s2n2_tke2_lt         !< [-]

! Various numbers
USE mo_data_tkesv, ONLY : &
 &  pi_o_2              , & !< pi/2.
 &  pi_o_3              , & !< pi/3.
 &  cn1o3               , & !< 1./3 .
 &  cn2o3               , & !< 2./3 .
 &  cn4o3               , & !< 4./3 .
 &  sqrt2               , & !< SQRT(2.)
 &  sqrt2pi                 !< SQRT(2.*pi)

!===================================================================================================

IMPLICIT NONE

PRIVATE

! Derived constants
REAL (KIND=wp), PARAMETER ::      &
 &  Rvd = vtmpc1+1._wp          , & !< Ratio of gas constants (rv/rd) [-]
 &  cpd_o_rd = 1._wp/rd_o_cpd       !< cpd/rd [-]

! Derived constants in the stability functions for scalars
REAL (KIND=wp), PARAMETER ::                               &
 &  a1  = 2._wp*H1*Ctt*Ctt                               , & !< [-]
 &  a3  = 3._wp*Ctt*Ctt                                  , & !< [-]
 &  cc1 = -2._wp*Ctt*Ctt*Fu*Ft*(C2-2._wp*C1-1.5_wp*Ct1)  , & !< [-]
 &  cc2 = 3._wp*Ft*Ctt*Ctt                               , & !< [-]
 &  k1  = 2._wp*Ctt                                      , & !< [-]
 &  k2  = 3._wp*Ctt*Ctt                                      !< [-]

! Entities that should be accessible from outside the present module
PUBLIC ::                        &
 &  init_light_turb_tkesv      , & !< Procedure, initialization of the TKESV scheme
                                   !< (using TKESVlight equilibrium TKE and steady-state
                                   !< diffusion equations for TKE and scalar (co)variances)
 &  init_turb_tkesv            , & !< Procedure, initialization of the TKESV scheme (full-fledged version)
 &  turb_tkesv                     !< Procedure, time stepping of the TKESV scheme

!===================================================================================================

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

CONTAINS

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!===================================================================================================

!>
!! Prognostic variables of the TKESV scheme are advanced one time step.
!!

SUBROUTINE turb_tkesv (                                    &
 &  ie, ke, i_start, i_end,                                & !< In
 &  kstart_moist,                                          & !< In
 &  dt,                                                    & !< In
 &  hhl, rdz_half, rdz_full,                               & !< In
 &  ps, rho, epr,                                          & !< In
 &  gz0,                                                   & !< In
 &  t_g, qv_s,                                             & !< In
 &  shfl_s, qvfl_s, umfl_s, vmfl_s,                        & !< In
 &  lbc_tt, lbc_tq, lbc_qt, lbc_qq,                        & !< In
 &  u, v,                                                  & !< In
 &  t, qv, qc,                                             & !< In
 &  tke, tt, qq, qt,                                       & !< In
 &  ltmpcor,                                               & !< In
                                                             !<
 &  tkvm, tkvh, rcld,                                      & !< Out
 &  u_tens, v_tens, t_tens, qv_tens, qc_tens, tke_tens,    & !< Out
 &  tke_new, tt_new, qq_new, qt_new,                       & !< Out
                                                             !<
 &  tvm,                                                   & !< InOut
                                                             !<
 &  hdef2, hdiv,                                           & !< In, optional
 &  l_hori, dp0,                                           & !< In, optional
 &  trop_mask, innertrop_mask, l_pat,                      & !< In, optional
 &  tkred_sfc, tkred_sfc_h,                                & !< In, optional
 &  ut_sso, vt_sso,                                        & !< In, optional
                                                             !<
 &  edr,                                                   & !< Out, optional
 &  tket_hshr,                                             & !< Out, optional
 &  tet_flux, vap_flux, liq_flux                           & !< Out, optional
 &                                                         )

! In the future, potential-temperature tendency may be used
! instead of absolute-temperature tendency.

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

! Procedure arguments

! "(fl)" and "(hl)" indicate full levels and half levels, respectively.

! Input arguments

INTEGER, INTENT(IN) :: &
 &  ie               , & !< number of grid points in the horizontal direction
 &  ke               , & !< index of the lowest full model level
 &  i_start          , & !< start index of horizontal loop
 &  i_end            , & !< end index of horizontal loop
 &  kstart_moist         !< index of the highest level for the treatment of clouds

REAL (KIND=wp), INTENT(IN) :: &
 &  dt          !< time step                                  [ s ]

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  hhl       , & !< height of model half levels              [ m ]
 &  rdz_half      !< inverse depth of half layers             [ m^{-1} ]
                  !< (inverse distance between adjacent full levels)

! Note 'KIND=vp' instead of 'KIND=wp'
REAL (KIND=vp), DIMENSION(:,:), INTENT(IN) :: &
 &  rdz_full      !< inverse depth of full layers             [ m^{-1} ]
                  !< (inverse distance between adjacent half levels)

REAL (KIND=wp), DIMENSION(:), INTENT(IN) :: &
 &  gz0     , & !< roughness length * g                       [ m^{2} s^{-2} ]
 &  ps      , & !< surface pressure                           [ Pa ]
 &  t_g     , & !< surface temperature                        [ K ]
 &  qv_s        !< surface specific humidity                  [ Kg Kg^{-1} ]

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  rho     , & !< total density of air (fl)                  [ Kg m^{-3} ]
 &  epr         !< Exner pressure (fl)                        [ - ]

REAL (KIND=wp), DIMENSION(:), INTENT(IN) :: &
 &  shfl_s  , & !< surface sensibe heat flux                  [ W m^{-2} ]
 &  qvfl_s  , & !< surface flux of water vapor                [ Kg m^{-2} s^{-1} ]
 &  umfl_s  , & !< u-component of surface momentum flux       [ Kg m^{-1} s^{-2} ]
 &  vmfl_s      !< v-component of surface momentum flux       [ Kg m^{-1} s^{-2} ]

! The following fields are required to set the lower boundary conditions for the scalar (co)variances
! that are consistent with the tile approach (note physical dimensions)
REAL (KIND=wp), DIMENSION(:), INTENT(IN) :: &
 &  lbc_tt  , &  !< variable used to set lower b.c. for tt    [ K W m^{-2} ]
 &  lbc_tq  , &  !< variable used to set lower b.c. for qt    [ Kg K m^{-2} s^{-1} ]
 &  lbc_qt  , &  !< variable used to set lower b.c. for qt    [ Kg W m^{-5} ]
 &  lbc_qq       !< variable used to set lower b.c. for qq    [ Kg^{2} m^{-5} s^{-1} ]

! Mean quantities at previous time step
REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  u       , & !< zonal wind component (fl)                  [ m s^{-1} ]
 &  v       , & !< meridional wind component (fl)             [ m s^{-1} ]
 &  t       , & !< absolute temperature (fl)                  [ K ]
 &  qv      , & !< specific humidity (fl)                     [ Kg Kg^{-1} ]
 &  qc          !< specific cloud water content (fl)          [ Kg Kg^{-1} ]

! Second-order moments at previous time step
REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  tke     , & !< TKE (hl)                                   [ m^{2} s^{-2} ]
 &  tt      , & !< temperature variance (hl)                  [ K^{2} ]
 &  qq      , & !< humidity variance (hl)                     [ (Kg Kg^{-1})^{2} ]
 &  qt          !< temperature-humidity covariance (hl)       [ K (Kg Kg^{-1}) ]

! Logical switch
LOGICAL, INTENT(IN) ::        &
 &  ltmpcor                     !< .TRUE. means that TKE dissipation heating
                                !< is accounted for in the mean temperature equation

! Output arguments

REAL (KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 &  tkvm    , & !< diffusion coefficient for mean velocity (hl)  [ m^{2} s^{-1} ]
 &  tkvh        !< diffusion coefficient for mean scalars (hl)   [ m^{2} s^{-1} ]

REAL (KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 &  rcld        !< standard deviation of linearized              [ Kg Kg^{-1} ]
                !< saturation deficit/excess (s-variable) (hl)

REAL (KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 &  u_tens  , & !< tendency of u-component of velocity (fl)      [ m s^{-2} ]
 &  v_tens  , & !< tendency of v-component of velocity (fl)      [ m s^{-2} ]
 &  t_tens  , & !< tendency of absolute temperature (fl)         [ K s^{-1} ]
 &  qv_tens , & !< tendency of specific humidity (fl)            [ (Kg Kg^{-1}) s^{-1} ]
 &  qc_tens     !< tendency of specific cloud water content (fl) [ (Kg Kg^{-1}) s^{-1} ]

REAL (KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 &  tke_tens    !< tendency of TKE (hl)                          [ m^{2} s^{-3} ]

REAL (KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 &  tke_new , & !< updated TKE (hl)                              [ m^{2} s^{-2} ]
 &  tt_new  , & !< updated temperature variance (hl)             [ K^{2} ]
 &  qq_new  , & !< updated humidity variance (hl)                [ (Kg Kg^{-1})^{2} ]
 &  qt_new      !< updated temperature-humidity covariance (hl)  [ K (Kg Kg^{-1}) ]

! Input optional arguments

! Quantity required to use Dirichlet b.c. for mean velocity at the surface
REAL (KIND=wp), DIMENSION(:), INTENT(INOUT) :: &
 & tvm          !< surface-layer transfer velocity for momentum [ m s^{-1} ]

! Quantities required to compute Ri-dependent diffusion coefficients
! that modify (limit from below) diffusion coefficients of the TKESV scheme
! Note 'KIND=vp' instead of 'KIND=wp'

REAL (KIND=vp), DIMENSION(:,:), OPTIONAL, INTENT(IN) :: &
 &  hdef2,         & !< horizontal deformation squared (hl)           [ s^{-2} ]
 &  hdiv             !< horizontal divergence (hl)                    [ s^{-1} ]

REAL (KIND=wp), DIMENSION(:), OPTIONAL, INTENT(IN) :: &
 &  l_hori           !< horizontal lenght scale                       [ m ]
                     !< (proportional to the horizontal grid size)

REAL (KIND=wp), DIMENSION(:,:), OPTIONAL, INTENT(IN) :: &
 &  dp0              !< pressure thickness of layer (fl)              [ Pa ]

REAL (KIND=wp), DIMENSION(:), OPTIONAL, INTENT(IN) :: &
 &  trop_mask        , & !< mask factor (1 - within tropics, 0 - within extra-tropics)         [ - ]
 &  innertrop_mask   , & !< mask factor                                                        [ - ]
 &  l_pat            , & !< pattern length (effective length scale of thermal heterogeneities) [ m ]
 &  tkred_sfc        , & !< reduction factor for minimum diffusion coefficients for momentum near the surface [ - ]
 &  tkred_sfc_h          !< reduction factor for minimum diffusion coefficients for scalars near the surface [ - ]

! Quantities required to describe coupling with the SSO scheme
! Note that 'ut_sso' and 'vt_sso' contain non-orographic GWD momentum tendency
! if TKE dissipative heating is calculated within turbulence scheme ('ltmpcor=.TRUE.)
REAL (KIND=wp), DIMENSION(:,:), OPTIONAL, INTENT(IN) :: &
 &  ut_sso,        & !< u-tendency due to the SSO effects (fl)      [ m s^{-2} ]
 &  vt_sso           !< v-tendency due to the SSO effects (fl)      [ m s^{-2} ]

! Output optional arguments

REAL (KIND=wp), DIMENSION(:,:), OPTIONAL, INTENT(OUT) :: &
 &  edr                    , & !< eddy dissipation rate of TKE (EDR) (hl) [ m^{2} s^{-3} ]
 &  tket_hshr              , & !< TKE source (tendency) due to horizontal shear effects (hl) [ m^{2} s^{-3} ]
 &  tet_flux               , & !< vertical flux of theta (positive upward) (hl) [ K m^{-2} s^{-1} ]
 &  vap_flux               , & !< vertical flux of qv (positive upward) (hl) [ Kg m^{-2} s^{-1} ]
 &  liq_flux                   !< vertical flux of qc (positive upward) (hl) [ Kg m^{-2} s^{-1} ]

!===================================================================================================

! Local paramaters

! Array dimensions, indices, etc.
! The order of indices of prognostic variables matters;
! if the order is changed, the respective DO loops over variables should be modified accordingly.
! Mean scalar quantities must have indices ranging from 1 to 'nmeanscal'
! (otherwise 'bou' and 'div_buo' arrays are not handled correctly).
INTEGER, PARAMETER :: &
 &  numvar = 10     , & !< number of prognostic variables handled by the TKESV scheme
 &  nmeanscal = 3   , & !< number of mean scalar quantities handled by the TKESV scheme
 &  nt   = 1        , & !< index of temperature
 &  nqv  = 2        , & !< index of specific humidity or of total water specific humidity
 &  nqc  = 3        , & !< index of specific cloud water content
 &  nu   = 4        , & !< index of u-component of velocity
 &  nv   = 5        , & !< index of v-component of velocity
 &  ntke = 6        , & !< index of TKE
 &  ntt  = 7        , & !< index of temperature variance
 &  nqt  = 8        , & !< index of temperature-humidity covariance
 &  nqq  = 9            !< index of humidity variance

!===================================================================================================

! Local variables

! Variables used to call model abort if errors are encountered
CHARACTER(len=256) :: &
 &  nameerr         , &  !< name of procedure where an error occurs
 &  texterr              !< error/warning message text

! Variable(s) used to solve tridiagonal linear equation systems
CHARACTER(len=44) :: &
 &  low_bc_type_meanscl  !< type of surface boundary condition for mean scalars

! Storage variables
LOGICAL ::        &
&  lstr_1            !< storage variable
INTEGER ::        &
&  istr_1            !< storage variable
REAL (KIND=wp) :: &
 &  str_01      , &  !< storage variable
 &  str_02      , &  !< storage variable
 &  str_03      , &  !< storage variable
 &  str_04           !< storage variable

! Indices, etc.
INTEGER :: &
 &  kz, i, n, k  , & !< loop indices
 &  k_st_cld         !< index of the level above which clouds are not considered

! Thermodynamic quantities
REAL (KIND=wp) :: &
 &  q_s         , &  !< saturated specific humidity [-]
 &  dqsdt_at_tl , &  !< d q_s /d T [ K^{-1} ]
 &  A_th             !< thermodynamic factor [ K ]

! Variables used to compute various turbulence characteristics
REAL (KIND=wp) :: &
 &  tmp_buo          !< Storage variable used to compute non-local length scale [ m^{2} s^{-2} ]

! Variables used to compute stability functions
REAL (KIND=wp) :: &
 &  x           , &  !< stability function argument ('N2tau2') [-]
 &  y           , &  !< stability function argument ('S2tau2') [-]
 &  z           , &  !< stability function argument ('T2tau2') [-]
 &  alpha_rat        !< ratio of TKE to equilibrium TKE [-]

! Variables used to solve cubic equation
REAL (KIND=wp) :: &
 &  a_coef      , &  !< Coefficient of cubic equation
 &  b_coef      , &  !< Coefficient of cubic equation
 &  c_coef      , &  !< Coefficient of cubic equation
 &  d_coef      , &  !< Coefficient of cubic equation
 &  p_crdn      , &  !< Coefficient of depressed cubic equation
 &  q_crdn      , &  !< Coefficient of depressed cubic equation
 &  Q_discr     , &  !< Discriminant
 &  offset      , &  !< = RootOfDepressedEq - RootOfOriginalEq
 &  sqrt_Q      , &  !< Square root of discriminant
 &  alpha_c     , &  !< Storage variable
 &  beta_c      , &  !< Storage variable
 &  alpha3      , &  !< Cube of alpha
 &  beta3       , &  !< Cube of beta_c
 &  cos_arg     , &  !< Argument of COS function (case of three real roots)
 &  fctr             !< Factor (case of three real roots)

! Variables used to compute fractional cloud cover, buoyancy flux, and related quantities
REAL (KIND=wp) :: &
 &  sig         , & !< standard deviation of linearized saturation deficit/excess [-]
 &  q1          , & !< normalized standard deviation of linearized saturation deficit/excess [-]
 &  cld_intrp   , & !< cloud fraction intrpolated from full levels to half levels [-]
 &  cld_factor  , & !< coefficient in the buoyancy terms in the (co)variance equations [-],
                    !< required if the host-model non-conservative variables are used
 &  dq          , & !< linearized saturation deficit/excess [-]
 &  f_ng            !< factor in non-Gaussian correction in the formulations of
                    !< of the buoyancy terms in the (co)variance equations

! Storage variables used to compute stability functions
REAL(KIND=wp) :: b1, b2, b3, b4, d2, d3, e2, l1, l2, m2

!===================================================================================================

! Local arrays

! Array used to solve cubic equation
REAL (KIND=wp) :: &
 &  u_c(3)          !< Roots of cubic equations [ ]

! Vertical grid and related quantities
REAL (KIND=wp), DIMENSION(ie,ke) :: &
!_nu &  rdz_full  , & !< inverse depth of full layers [ m^{-1} ]
!_nu                  !< (inverse distance between adjacent half levels)
!_nu &  rdz_half      !< inverse depth of half layers [ m^{-1} ]
!_nu                  !< (inverse distance between adjacent full levels)
 &  hwght         !< weights used to interpolate full-level quantities to half levels [-]

! Arrays used to solve tridiagonal linear equation systems
REAL (KIND=wp), DIMENSION(ie,numvar) :: &
 &  lower                             , & !< array used to set lower b.c. (surface) [ ]
 &  upper                                 !< array used to set upper b.c. ('kz=k_st') [ ]
REAL (KIND=wp), DIMENSION(ie,ke) :: &
 &  a                             , & !< sweep coefficient [ ]
 &  b                             , & !< sweep coefficient [ ]
 &  c                             , & !< sweep coefficient [ ]
 &  f                                 !< sweep coefficient [ ]
REAL (KIND=wp), DIMENSION(ie,ke,numvar) :: &
 &  input_field                          , & !< variable being considered             [ ]
 &  source                               , & !< respective source term                [ ]
 &  lin_term                                 !< respective coefficient of linear term [ ]
REAL (KIND=wp), DIMENSION(ie,ke,numvar) :: &
 &  output_field                             !< solution of linear system [ ]

! Scalar fields and thermodynamic quantities (full levels)
REAL (KIND=wp), DIMENSION(ie,ke) :: &
 &  q_t       , & !< total water specific humidity [-] ([ Kg Kg^{-1} ])
 &  th_l      , & !< liquid water potential temperature [ K ]
 &  t_l       , & !< liquid water absolute temperature [ K ]
 &  th        , & !< potential temperature [ K ]
 &  temp_sgs  , & !< absolute temperature with due regard for fractional cloudiness [ K ]
 &  th_sgs    , & !< potential temperature with due regard for fractional cloudiness [ K ]
 &  th_v      , & !< virtual potential temperature with due regard for fractional cloudiness [ K ]
 &  svar          !< s-variable [-]

! Vertical gradients and related quantities (half levels)
! (note that surface values are not required)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  grad_th_l  , & !< vertical gradient of liquid water potential temperature [ K m^{-1} ]
 &  grad_q_t   , & !< vertical gradient of total water specific humidity [ m^{-1} ]
 &  grad_u     , & !< vertical gradient of u-component of velocity [ s^{-1} ]
 &  grad_v     , & !< vertical gradient of v-component of velocity [ s^{-1} ]
 &  S2             !< square of mean velocity shear [ s^{-2} ]

! Thermodynamic quantities (half levels)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  rho_hl                          , & !< air density at half levels [ Kg m^{-3} ]
 &  P_th_hl                         , & !< thermodynamic factor [ K^{-1} ]
 &  Q_th_hl                         , & !< thermodynamic factor [-]
 &  beta                            , & !< buoyancy parameter [ m s^{-2} K^{-1} ]
 &  bvf                             , & !< Brent-Vaisala frequency squared [ s^{-2} ]
 &  th_l_th_v                       , & !< liquid water potential temperature -
                                        !< virtual potential temperature covariance [ K^{2} ]
 &  q_t_th_v                        , & !< total water specific humidity -
                                        !< virtual potential temperature covariance [ K ]
 &  ss                              , & !< s-variable variance [-]
 &  dry_part                        , & !< interpolation coefficients for partially cloudy atmosphere [-]
 &  wet_part                            !< interpolation coefficients for partially cloudy atmosphere [ K ]
!_nu ! 'dry_part_g' and 'wet_part_g' may be used instead of 'dry_part' and 'wet_part' for some covariances
!_nu &  dry_part_g                      , & !< interpolation coefficients for partially cloudy atmosphere (Gaussian) [-]
!_nu &  wet_part_g                          !< interpolation coefficients for partially cloudy atmosphere (Gaussian) [ K ]

! Cloud related quantities (full levels)
REAL (KIND=wp), DIMENSION(ie,ke) :: &
 &  cld                 , & !< fractional cloud cover computed with a statistical cloud scheme [-]
 &  q_l_sgs             , & !< amount of cloud condensate (specific cloud water content) [ Kg Kg^{-1} ]
                            !< computed with a statistical cloud scheme [-]
 &  sk_s                    !< skewness of s-variable [-]

! Various turbulence quantities (2d fields)
REAL (KIND=wp), DIMENSION(ie) :: &
 &  th_v_kz                    , & !< Storage variable (virtual potential temperatures at half level)
                                   !< used to compute non-local length scale [ K ]
 &  buo_int_dw                 , & !< Storage variable (vertically integrated buoyancy)
                                   !< used to compute "downward" non-local length scale [ m^{2} s^{-2} ]
 &  buo_int_up                     !< Storage variable (vertically integrated buoyancy)
                                   !< used to compute "upward" non-local length scale [ m^{2} s^{-2} ]

! Various turbulence quantities (half levels)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  length          , & !< turbulence lengths scale (hl) [ m ]
 &  len_scale_dw    , & !< "downward" lengths scale in non-local length-scale formulation (hl) [ m ]
 &  len_scale_up    , & !< "upward" lengths scale in non-local length-scale formulation (hl) [ m ]
 &  Ri              , & !< gradient Richardson number [-]
 &  r_tau           , & !< dissipation time scale ratio (hl) [-]
 &  tau_diss        , & !< TKE dissipation time scale (hl) [ s ]
 &  tau             , & !< return-to-isotropy time scale (hl) [ s ]
 &  Pt              , & !< square of Turbulence Potential Energy made dimensionless with 'S^4*l^4' [-],
                        !< or square of dimensional TPE if TKESVlight is used [ m^{4} s^{-4} ]
 &  tau_e               !< product of turbulence time scale and TKE (hl) [ m^{2} s^{-1} ]
                        !< (to within a constant, this is a diffusion coefficient)

! Stability functions and related quantities (half levels)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  tke2                          , & !< TKE of the level 2.p scheme [ m^{2} s^{-2} ]
 &  Gm2                           , & !< derived quantity used to compute stability functions
 &  N2tau2                        , & !< square of Brent-Vaisala frequency times square of return-to-isotropy time scale [-]
 &  S2tau2                        , & !< square of mean velocity shear times square of return-to-isotropy time scale [-]
 &  T2tau2                        , & !< dimensionless turbulence potential energy [-]
 &  buo_factor                    , & !< factor in the non-gradient parts of the scalar-flux expressions [ m s^{-1} K^{-1} ]
 &  stab_mom                      , & !< stability function for momentum [-]
 &  stab_sclr                     , & !< stability function for scalars, gradient part [-]
 &  stab_sclr_ng                      !< stability function for scalars, non-gradient part [-]

! Diffusion coefficients for the second-order moments (full levels)
REAL (KIND=wp), DIMENSION(ie,ke) :: &
 &  diff_tke                      , & !< diffusion coefficient for TKE [ m^{2} s^{-1} ]
 &  diff_sv                           !< diffusion coefficient for scalar (co)variances [ m^{2} s^{-1} ]

! Diffusion coefficient for mean scalars and for third-order moments,
! auxiliary quantities in the second-moment equations (half levels)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  diff_sclr                       , & !< diffusion coefficient for mean scalar quantities [ m^{2} s^{-1} ]
 &  c_eps_var                       , & !< "Constant" in the dissipation term in the TKE equation
                                        !< (different values for stably and unstably stratified layers are used,
                                        !< or, alternatively, an interpolation between the two limiting values)
 &  c_tb                                !< "Constant" (parameter) in the buoyancy terms in the scalar-flux equations

! Note that 'diff_sclr' used within the framework of the TKESV scheme
! is not a good estimate of 'tkvh', if 'tkvh' is to be used (by ICON routines)
! within the framework of a down-grdient diffusion approximation.
! Setting 'tkvh' equal to 'tkvm' for the output is a better tentative option.
! A more physically sound approximation of 'tkvh' (diffusion of scalars)
! should be developed that is consistent with the TKESV scheme.

! Vertical fluxes of momentum and scalars and related quantities (half levels)
! (note that surface values are not required as they are part of the input)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  w_th_l                          , & !< vertical flux of liquid water potential temperature [ K m s^{-1} ]
 &  w_q_t                           , & !< vertical flux of total water content [ m s^{-1} ]
 &  w_th_v                          , & !< vertical flux of virtual temperature [ K m s^{-1} ]
 &  u_w                             , & !< vertical flux of zonal momentum component [ m^{2} s^{-2} ]
 &  v_w                                 !< vertical flux of meridional momentum component [ m^{2} s^{-2} ]

REAL (KIND=wp), DIMENSION(ie,ke+1,nmeanscal) :: &
 ! 'buo' is at half levels
 &  buo                                 !< buoyancy contributions to scalar fluxes (non-gradient terms) [ ]
REAL (KIND=wp), DIMENSION(ie,ke,nmeanscal) :: &
 ! 'dvi_buo' is at full levels
 &  div_buo                             !< divergence of buoyancy contributions to scalar fluxes [ ]

! Updated values of prognostic mean fields (full levels)
REAL (KIND=wp), DIMENSION(ie,ke) :: &
 &  u_new                         , & !< zonal wind component          [ m s^{-1} ]
 &  v_new                         , & !< meridional wind component     [ m s^{-1} ]
 &  t_new                         , & !< absolute temperature          [ K ]
 &  qv_new                        , & !< specific humidity             [ Kg Kg^{-1} ]
 &  qc_new                            !< specific cloud water content  [ Kg Kg^{-1} ]

! Quantities used in various formulations adopted from
! the one-equation TKE scheme operational within ICON NWP

! Small values used to specify minimum diffusion coefficients
! if 'l_tkmintro' or/and 'l_tkminstr' is/are set .FALSE.
REAL (KIND=wp), PARAMETER :: &
 &  val1_small = 1.E-5_wp  , & !< for mean velocity [m^{2} s^{-1}]
 &  val2_small = 2.E-5_wp      !< for mean scalar quantitie [m^{2} s^{-1}]

! Constants
REAL(KIND=wp), PARAMETER :: a_m = 0.92_wp
REAL(KIND=wp), PARAMETER :: d_h = 10.1_wp
REAL(KIND=wp), PARAMETER :: d_m = 16.6_wp
REAL(KIND=wp), PARAMETER :: c_tke = d_m**(1./3.)
REAL(KIND=wp), PARAMETER :: c_m=1.0_wp-1.0_wp/(a_m*c_tke)-6.0_wp*a_m/d_m   ! = 3*0.08
REAL(KIND=wp), PARAMETER :: b_m=1.0_wp-c_m
REAL(KIND=wp), PARAMETER :: d_2=1.0_wp/a_m
REAL(KIND=wp), PARAMETER :: d_4=6.0_wp*a_m
REAL(KIND=wp), PARAMETER :: d_5=3.0_wp*(d_h+d_4)

REAL (KIND=wp) :: &
 &  vel1        , &  !< storage variable used to compute TKE source due to SSO effects
 &  vel2             !< storage variable used to compute TKE source due to SSO effects

REAL(KIND=wp) :: a_hshr, sm_0, fakt, fakt2, wert,  &
 &               lay, x4i, x4, xri(ie,ke), hor_scale, shv, val1(ie,ke), val2(ie,ke)

!---------------------------------------------------------------------------------------------------
! End of header
!---------------------------------------------------------------------------------------------------

!===================================================================================================
! Start calculations
!---------------------------------------------------------------------------------------------------

! The Exner pressure (dimensionless) is used to compute the actual pressure (in Pa).
! The only exception is the surface, where the Exner pressure is not defined;
! the surface pressure is used at the surface.
! The Exner pressure is defined at full levels,
! and linear interpolation of the Exner pressure to half levels is used.

! Note that some vertical loops are through the entire column, not just from 'k_st' through 'ke',
! although the divergence of turbulent fluxes is computed up to 'kz=k_st' only.
! The quantities at levels higher than 'k_st' are required to determine
! non-local turbulence lenght scale (the air parcel can rise beyond 'k_st' level).

! Consistency check, terminate model integration
! if configuration switches and input parameters/fields are in conflict.

! TKE source due to horizontal velecity shear
IF(l_tkeshshr) THEN
  lstr_1 = PRESENT(hdef2) .AND. PRESENT(hdiv) .AND. PRESENT(l_hori)
  IF(.NOT.lstr_1) THEN
    WRITE(nameerr,*) "TKESV, turb_tkesv"
    WRITE(texterr,*) "l_tkeshshr=.TRUE. but the necessary input fields are not provided"
    CALL finish(TRIM(nameerr), TRIM(texterr))
  END IF
END IF

! TKE source due to SSO effects
IF(l_tkessso) THEN
  lstr_1 = PRESENT(ut_sso) .AND. PRESENT(vt_sso) .AND. PRESENT(dp0)
  IF(.NOT.lstr_1) THEN
    WRITE(nameerr,*) "TKESV, turb_tkesv"
    WRITE(texterr,*) "l_tkessso=.TRUE. but the necessary input fields are not provided"
    CALL finish(TRIM(nameerr), TRIM(texterr))
  END IF
END IF

! Minimum diffusion coeffecients in the troposphere
IF(l_tkmintro) THEN
  lstr_1 = PRESENT(l_pat) .AND. PRESENT(tkred_sfc) .AND. PRESENT(tkred_sfc_h)
  IF(.NOT.lstr_1) THEN
    WRITE(nameerr,*) "TKESV, turb_tkesv"
    WRITE(texterr,*) "l_tkmintro=.TRUE. but the necessary input fields are not provided"
    CALL finish(TRIM(nameerr), TRIM(texterr))
  END IF
END IF

! Minimum diffusion coeffecients in the stratosphere
IF(l_tkminstr) THEN
  lstr_1 = PRESENT(l_pat) .AND. PRESENT(tkred_sfc) .AND. PRESENT(tkred_sfc_h)  &
   &       .AND. PRESENT(trop_mask) .AND. PRESENT(innertrop_mask)
  IF(.NOT.lstr_1) THEN
    WRITE(nameerr,*) "TKESV, turb_tkesv"
    WRITE(texterr,*) "l_tkminstr=.TRUE. but the necessary input fields are not provided"
    CALL finish(TRIM(nameerr), TRIM(texterr))
  END IF
END IF

! The divergence of the flux of the specific cloud water content
! (i.e., the tendency of 'qc' due to turbulence)
! is considered up to the level 'kstart_moist' or 'k_st', whichever is lower.
k_st_cld = MAX(kstart_moist, k_st)

!---------------------------------------------------------------------------------------------------
! Vertical grid and related quantities
!---------------------------------------------------------------------------------------------------

! The primary vertical grid, i.e., the height of model half levels 'hhl',
! is passed to the TKESV scheme as an input field.
! The full levels are half-way between the half levels.
! If the TKESV scheme is used outside ICON, the quantities related to the primary grid
! must be specified by a user as examplified below.
! If the TKESV scheme is used within ICON, pre-computed ICON fields are used.

DO kz = 2, ke
  DO i = i_start, i_end
    ! 'rdz_full' is used to compute vertical gradients of half-level quantities.
    ! rdz_full(i,kz) = 1._wp/(hhl(i,kz)-hhl(i,kz+1))
    str_01 = hhl(i,kz-1)-hhl(i,kz+1)
    ! 'rdz_half' is used to compute vertical gradients of full-level quantities
    ! rdz_half(i,kz) = 2._wp/str_01
    ! 'hwght' is used to interpolate quantities defined at full levels to half levels
    hwght(i,kz) = (hhl(i,kz)-hhl(i,kz+1))/str_01
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Compute several quantities handled by the TKESV scheme
!---------------------------------------------------------------------------------------------------

! Thermodynamic quantities at full levels, except for 'r_tau' and 'beta' that are at half levels
DO kz = 1, ke
  DO i = i_start, i_end
    ! Total water specific humidity
    q_t(i,kz) = qv(i,kz)+qc(i,kz)
    ! Potential temperature
    th(i,kz) = t(i,kz)/epr(i,kz)
    ! Liquid water absolute temperature
    t_l(i,kz) = t(i,kz)-alvdcp*qc(i,kz)
    ! Liquid water potential temperature
    th_l(i,kz) = t_l(i,kz)/epr(i,kz)
    ! 'str_01' is the actual pressure computed with the Exner pressure
    str_01 = p0ref*EXP(cpd_o_rd*LOG(MAX(epr(i,kz),small)))
    ! N.B. Mixed phase can be considered using interpolation between 'sat_pres_water' and 'sat_pres_ice'
    ! Saturation specific humidity at 't_l'
    q_s = spec_humi(sat_pres_water(t_l(i,kz)), str_01)
    ! Derivative "d qs(T_l)/d T"
    dqsdt_at_tl = dqsatdT(q_s, t_l(i,kz))
    ! Thermodynamic factor
    str_02 = 1._wp+alvdcp*dqsdt_at_tl
    ! Linearized saturation deficit/excess (s-variable)
    svar(i,kz) = (q_t(i,kz)-q_s)/str_02
    ! Dissipation time scale ratio
    r_tau(i,kz) = crtau_ts
    ! Buoyancy parameter (note the sign) is computed with 'th' interpolated to half levels
    ! 'istr_1' is used to avoid "array reference out of bounds (0 < 1)".
    istr_1 = MAX(kz-1,1)
    str_03 = MERGE(th(i,kz)+(th(i,istr_1)-th(i,kz))*hwght(i,kz), th(i,kz), (kz > 1))
    beta(i,kz) = -grav/str_03
  END DO
END DO

! At this point, the total water specific humidity 'q_t', liquid water potential
! temperature 'th_l', and other thermodynamic variables are based on the quantities that come
! from the host model. Those quantities are computed with the aid of the grid-scale saturation
! adjustment procedure that does not account for the SGS variability of temperature and humidity.
! Hence, the specific cloud water content 'qc' is zero (no clouds) if the air is undersaturated
! with respect to the grid-box mean quantities.
! 'qc' from the host model must be zero above the level 'kstart_moist'.
! Note that the buoyancy parameter 'beta' is computed with the potential temperature 'th', and
! the dissipation time scale ratio 'r_tau' is taken to be constant.

! Vertical gradients of mean quantities, square of mean velocity shear, and density at half levels
! Gradients at the surface ('ke+1') are not required
DO kz = 2, ke
  DO i = i_start, i_end
    grad_u   (i,kz) = ( u   (i,kz-1) - u   (i,kz) )*rdz_half(i,kz)
    grad_v   (i,kz) = ( v   (i,kz-1) - v   (i,kz) )*rdz_half(i,kz)
    grad_th_l(i,kz) = ( th_l(i,kz-1) - th_l(i,kz) )*rdz_half(i,kz)
    grad_q_t (i,kz) = ( q_t (i,kz-1) - q_t (i,kz) )*rdz_half(i,kz)
    S2       (i,kz) = grad_u(i,kz)*grad_u(i,kz) + grad_v(i,kz)*grad_v(i,kz)
    ! Density interpolated linearly between the full levels
    rho_hl(i,kz) = rho(i,kz)+(rho(i,kz-1)-rho(i,kz))*hwght(i,kz)
  END DO
END DO

! Density at the uppermost half level is set equal to the density at the uppermost full level
DO i = i_start, i_end
  rho_hl(i,1) = rho(i,1)
END DO

! Thermodynamic quantities at half levels (note that weights 'hwght' are required);
! the values at the top of the domain 'kz=1' are not required,
! the values at 'kz=ke+1' are computed below.
DO kz = k_st, ke
  DO i = i_start, i_end
    ! Exner pressure interpolated linearly between the full levels
    str_01 = epr(i,kz)+(epr(i,kz-1)-epr(i,kz))*hwght(i,kz)
    ! Pressure from Exner pressure
    str_02 = p0ref*EXP(cpd_o_rd*LOG(MAX(str_01,small)))
    ! Liquid water absolute temperature interpolated linearly between the full levels
    str_03 = t_l(i,kz)+(t_l(i,kz-1)-t_l(i,kz))*hwght(i,kz)
    ! N.B. Mixed phase can be considered using interpolation between 'sat_pres_water' and 'sat_pres_ice'
    ! Saturation specific humidity
    q_s = spec_humi(sat_pres_water(str_03),str_02)
    ! Derivative "d qs(T_l)/d T"
    dqsdt_at_tl = dqsatdT(q_s,str_03)
    ! Thermodynamic factors
    P_th_hl(i,kz) = str_01*dqsdt_at_tl
    Q_th_hl(i,kz) = 1._wp+alvdcp*dqsdt_at_tl
    ! Variance of s-variable
    ss(i,kz) = (qq(i,kz)+P_th_hl(i,kz)*P_th_hl(i,kz)*tt(i,kz)-2._wp*P_th_hl(i,kz)*qt(i,kz))  &
     &       / (Q_th_hl(i,kz)*Q_th_hl(i,kz))
    ss(i,kz) = MAX(ss(i,kz),small)
  END DO
END DO

! Thermodynamic quantities at the surface
! Note that the diagnostic surface pressure is used
! since the Exner pressure is not defined at the surface.
DO i = i_start, i_end
  ! Virtual temperature at the surface
  str_01 = t_g(i)*(1.0_wp + vtmpc1*qv_s(i))
  ! Air density at the surface
  rho_hl(i,ke+1) = ps(i)/(rd*str_01)
  ! Saturation specific humidity
  q_s = spec_humi(sat_pres_water(t_g(i)),ps(i))
  ! Note that 'sat_pres_ice' may be used where the ground temperature is below the freezing point
  ! (the use of grid-box mean 't_g' is not quite consistent with tile approach,
  ! but it is a sufficiently accurate approximation)
  ! q_s = MERGE(spec_humi(sat_pres_water(t_g(i)),ps(i)), spec_humi(sat_pres_ice(t_g(i)),ps(i)), (t_g(i) >= tmelt))
  ! Derivative "d qs(T_g)/d T"
  dqsdt_at_tl = dqsatdT(q_s,t_g(i))
  ! Thermodynamic factors
  P_th_hl(i,ke+1) = EXP(rd_o_cpd*LOG(ps(i)/p0ref))*dqsdt_at_tl
  Q_th_hl(i,ke+1) = 1._wp+alvdcp*dqsdt_at_tl
  ! Variance of s-variable
  ss(i,ke+1) = (qq(i,ke+1)+P_th_hl(i,ke+1)*P_th_hl(i,ke+1)*tt(i,ke+1)-2._wp*P_th_hl(i,ke+1)*qt(i,ke+1))  &
   &         / (Q_th_hl(i,ke+1)*Q_th_hl(i,ke+1))
  ss(i,ke+1) = MAX(ss(i,ke+1),small)
END DO

!---------------------------------------------------------------------------------------------------
! Saturation adjustment with due regard for the SGS variability and clouds
!---------------------------------------------------------------------------------------------------

! The second-order moments are at half levels,
! while the cloud related quantities in this section are at full levels.
! Note that cloud effects are considered up to the level 'k_st_cld'.

! Standard deviation of linearized saturation deficit/excess (s-variable)
! Note that 'rcld' is defined at half levels, but the full-level values are stored in the same aray
! that is used as an input for cloud schemes.
! For the TKESV-scheme output, 'rcld' is defined at half levels (see below).
DO kz = k_st_cld, ke
  DO i = i_start, i_end
    ! 'rcld' squared at full levels is computed by a linear intrpolation of 'ss' that is defined at half levels.
    rcld(i,kz) = SQRT(0.5_wp*(ss(i,kz)+ss(i,kz+1)))
  END DO
END DO

! Fractional cloud cover and the amount of cloud condensate
Stat_Cloud_Schemes: SELECT CASE(i_sgscld)
CASE(iBechtold) Stat_Cloud_Schemes
  ! Quasi-Gaussian scheme with exponential-tail formulation at (strong) grid-scale undersaturation,
  ! the Bechtold et al. (1995) version
  CALL sgscld_b95(k_st_cld, ke, i_start, i_end,  & !< In
   &              svar, rcld, q_t,               & !< In
   &              cld, q_l_sgs)                    !< Out
CASE(iDoubleGauss) Stat_Cloud_Schemes
  ! Three-parameter double-Gaussian scheme
  CALL sgscld_dblgauss(k_st_cld, ke, i_start, i_end,  & !< In
   &                   svar, rcld, sk_s, q_t,         & !< In
   &                   cld, q_l_sgs)                    !< Out
CASE(iGauss) Stat_Cloud_Schemes
  ! Quasi-Gaussian scheme
  CALL sgscld_gauss(k_st_cld, ke, i_start, i_end,  & !< In
   &                svar, rcld, q_t,               & !< In
   &                cld, q_l_sgs)                    !< Out
CASE(iCuijpers) Stat_Cloud_Schemes
  ! Quasi-Gaussian scheme with exponential-tail formulation at (strong) grid-scale undersaturation,
  ! the Cuijpers and Bechtold (1995) version
  CALL sgscld_cnb95(k_st_cld, ke, i_start, i_end,  & !< In
   &                svar, rcld, q_t,               & !< In
   &                cld, q_l_sgs)                    !< Out
CASE DEFAULT Stat_Cloud_Schemes
  ! Terminate model execution
  WRITE(nameerr,*) "TKESV, turb_tkesv"
  WRITE(texterr,*) "Wrong choice of cloud scheme (i_sgscld)"
  CALL finish(TRIM(nameerr), TRIM(texterr))
END SELECT Stat_Cloud_Schemes

! Fractional cloudiness is considered up to the level 'k_st_cld'
DO kz = 1, k_st_cld-1
  DO i = i_start, i_end
    rcld   (i,kz) = 0._wp
    cld    (i,kz) = 0._wp
    q_l_sgs(i,kz) = 0._wp
  END DO
END DO

! 'rcld' at half levels for the output
! Note that 'rcld' for the output does not contain a factor of '1/Q_th_hl'.
! This is requred to provide a correct input to the 'cover_koe' cloud scheme.
! It may be advantageous, however, to make use of 'rcld' that is computed consistently at one place
! and has a clear physical meaning. Recall that the quantity 'rcld' is the standard deviation of linearized
! saturation deficit/excess (s-variable), whereas the quantity 'rcld*Q_th_hl' is somewaht weird
! and has no clear phyical meaning.
DO kz = k_st_cld, ke+1
  DO i = i_start, i_end
    rcld(i,kz) = SQRT(ss(i,kz))*Q_th_hl(i,kz)
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Absolute temperature, potential temperature, and virtual potential temperature
! with due regard for the fractional cloudiness computed with the statisitcal cloud scheme
!---------------------------------------------------------------------------------------------------

! DO loop is through the entire column ('th_v' is required to compute non-local length scale)
! Quantities are at full levels
DO kz = 1, ke
  DO i = i_start, i_end
    temp_sgs(i,kz) = t_l(i,kz)+alvdcp*q_l_sgs(i,kz)
    th_sgs(i,kz)   = temp_sgs(i,kz)/epr(i,kz)
    th_v(i,kz)     = th_sgs(i,kz)*(1._wp+(Rvd-1._wp)*q_t(i,kz)-Rvd*q_l_sgs(i,kz))
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Interpolation coefficients for partially cloudy atmosphere, Brent-Vaisala frequency
!---------------------------------------------------------------------------------------------------

! Quantities in this section are at half levels (weights 'hwght' are required for interpolation).
! DO loops are from '*' to 'ke', however, as the values at the surface ('ke+1') are not required.

! Cloud effects are considred up to the level 'k_st_cld'
DO kz = k_st_cld, ke   ! Vertical loop
DO i = i_start, i_end  ! Horizontal loop

  ! Standard deviation of s-variable [-]
  sig = SQRT(ss(i,kz))

  ! Exner pressure interpolated linearly between the full levels
  str_01 = epr(i,kz)+(epr(i,kz-1)-epr(i,kz))*hwght(i,kz)
  ! Pressure from Exner pressure
  str_02 = p0ref*EXP(cpd_o_rd*LOG(MAX(str_01,small)))
  ! Liquid water temperature at half levels
  str_03 = t_l(i,kz)+(t_l(i,kz-1)-t_l(i,kz))*hwght(i,kz)
  ! N.B. Mixed phase can be considered using interpolation between 'sat_pres_water' and 'sat_pres_ice'
  ! Saturation specific humidity
  q_s = spec_humi(sat_pres_water(str_03),str_02)
  ! Specific total water content at half levels
  str_01 = q_t(i,kz)+(q_t(i,kz-1)-q_t(i,kz))*hwght(i,kz)
  ! Linearized saturation deficit/excess
  dq  = (str_01-q_s)/Q_th_hl(i,kz)

  ! Potential temperature at half levels
  str_02 = th_sgs(i,kz)+(th_sgs(i,kz-1)-th_sgs(i,kz))*hwght(i,kz)
  ! Absolute temperature at half levels
  str_03 = temp_sgs(i,kz)+(temp_sgs(i,kz-1)-temp_sgs(i,kz))*hwght(i,kz)
  ! Specific cloud water content at half levels
  str_04 = q_l_sgs(i,kz)+(q_l_sgs(i,kz-1)-q_l_sgs(i,kz))*hwght(i,kz)
  ! Thermodynamic factor
  A_th = (str_02/str_03)*alvdcp*(1._wp+(Rvd-1._wp)*str_01-Rvd*str_04) - Rvd*str_02

  ! Cloud fraction interpolated linearly between the full levels
  cld_intrp = cld(i,kz)+(cld(i,kz-1)-cld(i,kz))*hwght(i,kz)

  ! Set non-Gaussian factor to one (corresponds to Gaussian formulations
  ! of the buoyancy terms in the (co)variance equations)
  f_ng = 1._wp

  ! Compute non-Gaussian factor (where it deviaties from the Gaussian limit)
  Sig_Large_Small: IF(sig > small) THEN
    ! Normalized linearized saturation deficit/excess
    q1 = dq/sig
    NonGauss_Factor: SELECT CASE(i_sgscld)
    CASE(iBechtold) NonGauss_Factor
      ! Bechtold et al. (1995) scheme
      IF(q1 < 0._wp) THEN
        ! Grid-scale undersaturation, use non-Gaussian formulation
        f_ng = MERGE(1.0_wp+(1.0_wp-q_crit_exp)*q1/q_crit_exp, 2.0_wp-q1, (q1 > q_crit_exp))
      ENDIF
        ! Otherwise (grid-scale oversaturation), keep Gaussian formulation
    CASE(iDoubleGauss) NonGauss_Factor
      ! Three-parameter double-Gaussian scheme
      ! Non-Gaussian formulation is used at grid-scale undersaturation
      f_ng = MERGE(1.0_wp-4.0_wp*(sk_s(i,kz)+(sk_s(i,kz-1)-sk_s(i,kz))*hwght(i,kz))*q1, f_ng, (q1 < 0._wp))
    CASE (iCuijpers) NonGauss_Factor
      ! Cuijpers and Bechtold (1995) scheme
      ! Non-Gaussian formulation is used at grid-scale undersaturation
      f_ng = MERGE(EXP(-1.4_wp*MAX(q1,-10._wp)), f_ng, (q1 < 0._wp))
    CASE DEFAULT NonGauss_Factor
      ! Keep 'f_ng=1' that corresponds to Gaussian formulations
    END SELECT NonGauss_Factor
    ! Limit the product 'f_ng*cld_intrp' by 1
    str_03 = MIN(f_ng*cld_intrp, 1._wp)
  ELSE Sig_Large_Small
    ! If SGS fluctuations of 's' are negligible ('sig' is very small), use 0/1 approach
    ! (the product 'f_ng*cld_intrp' is either 0 or 1 depending on the sign of 'dq').
    str_03 = MERGE(1._wp, 0._wp, (dq > 0._wp))
  END IF Sig_Large_Small

  ! Interpolation coefficients between "dry" and "wet" limits
  dry_part(i,kz) = 1._wp + (Rvd-1._wp)*str_01 - Rvd*str_04 - str_03*A_th*P_th_hl(i,kz)/Q_th_hl(i,kz)
  wet_part(i,kz) = (Rvd-1._wp)*str_02                    + str_03*A_th/Q_th_hl(i,kz)

!_nu ! 'dry_part_g' and 'wet_part_g' may be used instead of 'dry_part' and 'wet_part'
!_nu  ! Gaussian interpolation coefficients between "dry" and "wet" limits
!_nu  ! ('f_ng'=1, 'cld_intrp' is used for interpolation)
!_nu  dry_part_g(i,kz) = 1._wp + (Rvd-1._wp)*str_01 - Rvd*str_04 - cld_intrp*A_th*P_th_hl(i,kz)/Q_th_hl(i,kz)
!_nu  wet_part_g(i,kz) = (Rvd-1._wp)*str_02                    + cld_intrp*A_th/Q_th_hl(i,kz)

END DO  ! End of horizontal loop
END DO  ! End of vertical loop

! Effect of clouds above the level 'k_st_cld' is ignored
! Levels 'k_st' through 'k_st_cld-1'
IF(k_st < k_st_cld) THEN
  DO kz = k_st, k_st_cld-1
    DO i = i_start, i_end
      str_01 = q_t(i,kz)+(q_t(i,kz-1)-q_t(i,kz))*hwght(i,kz)
      str_02 = th_sgs(i,kz)+(th_sgs(i,kz-1)-th_sgs(i,kz))*hwght(i,kz)
      dry_part(i,kz) = 1._wp + (Rvd-1._wp)*str_01
      wet_part(i,kz) = (Rvd - 1._wp)*str_02
!_nu ! 'dry_part_g' and 'wet_part_g' may be used instead of 'dry_part' and 'wet_part'
!_nu  dry_part_g(i,kz) = 1._wp + (Rvd-1._wp)*str_01
!_nu  wet_part_g(i,kz) = (Rvd - 1._wp)*str_02
    END DO
  END DO
END IF

! Brent-Vaisala frequency squared
! (actually, minus Brent-Vaisala frequency squared since 'beta' is negative)
DO kz = k_st, ke
  DO i = i_start, i_end
    bvf(i,kz) = beta(i,kz)*(grad_th_l(i,kz)*dry_part(i,kz) + grad_q_t(i,kz)*wet_part(i,kz))
!_nu    ! 'bvf' based on Gaussian interpolation coefficients between "dry" and "wet" limits
!_nu    bvf(i,kz) = beta(i,kz)*(grad_th_l(i,kz)*dry_part_g(i,kz) + grad_q_t(i,kz)*wet_part_g(i,kz))
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Stability-dependent parameters in the TKE equation
!---------------------------------------------------------------------------------------------------

! "Constant" in the dissipation term in the TKE equation (half levels)
! Different values for stably and unstably stratified layers are used
! (alternatively, an interpolation between the two limiting values can be used)
DO kz = k_st, ke
  DO i = i_start, i_end
    ! Use different values in stable and unstable stratification
    c_eps_var(i,kz) = MERGE(c_eps_ssl, c_eps, (-bvf(i,kz) > 0._wp))
  END DO
END DO

!_nu ! In stable stratification, use interpolation between the two limiting values
!_nu DO kz = k_st, ke
!_nu   DO i = i_start, i_end
!_nu     IF(-bvf(i,kz) > 0._wp) THEN
!_nu       str_01 = bvf(i,kz)/beta(i,kz)
!_nu       c_eps_var(i,kz) = c_eps + (c_eps_ssl-c_eps)*  &
!_nu        &  ( ATAN((str_01-csslani_shift_ts)*csslani_slope_ts) - ATAN(-csslani_shift_ts*csslani_slope_ts) ) /  &
!_nu        &  ( pi_o_2                                           - ATAN(-csslani_shift_ts*csslani_slope_ts) )
!_nu     ELSE
!_nu       c_eps_var(i,kz) = c_eps
!_nu     END IF
!_nu   END DO
!_nu END DO

!---------------------------------------------------------------------------------------------------
! Turbulent length and time scales
!---------------------------------------------------------------------------------------------------

! Turbulence length an time scales are at half levels
! Note that all turbulence time scales, i.e., the dissipation time scales and
! the return-to-isotropy time scales for different variables, are set proportional to each other.
! In the computations below, the TKE dissipation time scale 'tau_diss' is the same as
! the return-to-isotropy time scale 'tau'. Both 'tau_diss' and 'tau' are kept, however,
! as more advanced parameterizations can be used in the future,
! where 'tau_diss' and 'tau' are different.

Length_Time_Scales: SELECT CASE(i_lengthtype)

CASE(iBlackadar) Length_Time_Scales
  ! Blackadar-type formulation (length and time scales are independent of stratification)

  DO kz = k_st, ke
    DO i = i_start, i_end
      ! Ad hoc tuning of length scale (see comments in 'mo_data_tkesv')
      str_01 = akt*(hhl(i,kz)-hhl(i,ke+1)) + lz0flag*akt*gz0(i)/grav
      length(i,kz) = str_01*l_inf/(str_01+l_inf)
      str_02 = length(i,kz)/c_eps_var(i,kz)
      tau(i,kz) = str_02/MAX(SQRT(tke(i,kz)),small)
      ! Clip 'tau' (not necessarily required; 'tau(i,kz) < small' is an exotic case)
      tau(i,kz) = MERGE(tau_ri_ref, tau(i,kz), (tau(i,kz) < small))
      tau_diss(i,kz) = tau(i,kz)
      ! Clipping 'tau' has no effect on 'tau_e'
      tau_e(i,kz) = str_02*SQRT(tke(i,kz))
    END DO
  END DO

CASE(iBlackadarN) Length_Time_Scales
  ! Blackadar-type formulation with buoyancy correction in stable stratification

  DO kz = k_st, ke
    DO i = i_start, i_end
      ! Ad hoc tuning of length scale (see comments in 'mo_data_tkesv')
      str_01 = akt*(hhl(i,kz)-hhl(i,ke+1)) + lz0flag*akt*gz0(i)/grav
      str_02 = l_inf*str_01*SQRT(MAX(-bvf(i,kz),0._wp))/c_n
      str_03 = l_inf*str_01/(MAX(SQRT(tke(i,kz)),small)*(l_inf+str_01)+str_02)
      length(i,kz) = str_03*SQRT(tke(i,kz))
      tau(i,kz) = str_03/c_eps_var(i,kz)
      ! Clip 'tau' (not necessarily required; 'tau(i,kz) < small' is an exotic case)
      tau(i,kz) = MERGE(tau_ri_ref, tau(i,kz), (tau(i,kz) < small))
      tau_diss(i,kz) = tau(i,kz)
      ! 'tau_e' is computed after 'tau' is clipped
      tau_e(i,kz) = tau(i,kz)*tke(i,kz)
    END DO
  END DO

CASE(iNonLocal) Length_Time_Scales
  ! Non-local length-scale formulation

  ! Buoyancy parameter at the surface
  DO i = i_start, i_end
    ! Potential temperature at the surface
    str_01 = t_g(i)* EXP(rd_o_cpd*LOG(p0ref/ps(i)))
    beta(i,ke+1) = -grav/str_01
  END DO

  Lnonloc_Vertical_Loop: DO kz = k_st, ke
    ! Storage arrays
    DO i = i_start, i_end
      buo_int_dw(i) = 0._wp
      buo_int_up(i) = 0._wp
      len_scale_dw(i,kz) = 0._wp
      len_scale_up(i,kz) = 0._wp
      ! Virtual potential temperature at half level 'kz'
      th_v_kz(i) = th_v(i,kz)+(th_v(i,kz-1)-th_v(i,kz))*hwght(i,kz)
    END DO
    ! "Downward" length scale
    ! Vertical loop from the level considered down to the surface
    Lnl_Downward_loop: DO k = kz+1, ke+1
      ! Horizontal loop
      DO i = i_start, i_end
        IF(buo_int_dw(i) < tke(i,kz)) THEN
          tmp_buo = buo_int_dw(i)
          str_01 = hhl(i,k-1)-hhl(i,k)
          ! Minus buoyancy parameter at full level 'k-1'
          str_02 = -0.5_wp*(beta(i,k-1)+beta(i,k))
          buo_int_dw(i) = buo_int_dw(i) + str_02*(th_v_kz(i)-th_v(i,k-1))*str_01
          IF(buo_int_dw(i) > tke(i,kz)) THEN
            len_scale_dw(i,kz) = len_scale_dw(i,kz)+str_01  &
             &                 * (tke(i,kz)-tmp_buo)/MAX(buo_int_dw(i)-tmp_buo,small)
          ELSE
            len_scale_dw(i,kz) = len_scale_dw(i,kz)+str_01
          END IF
        END IF
      END DO  ! End of horizontal loop
    END DO Lnl_Downward_loop
    ! "Upward" length scale
    ! Vertical loop from the level considered up to the domain top
    Lnl_Upward_loop: DO k = kz-1, 1, -1
      ! Horizontal loop
      DO i = i_start, i_end
        IF(buo_int_up(i) < tke(i,kz)) THEN
          tmp_buo = buo_int_up(i)
          str_01 = hhl(i,k)-hhl(i,k+1)
          ! Minus buoyancy parameter at level 'k'
          str_02 = -0.5_wp*(beta(i,k)+beta(i,k+1))
          buo_int_up(i) = buo_int_up(i) + str_02*(th_v(i,k)-th_v_kz(i))*str_01
          IF(buo_int_up(i) > tke(i,kz)) THEN
            len_scale_up(i,kz) = len_scale_up(i,kz)+str_01  &
             &                 * (tke(i,kz)-tmp_buo)/MAX(buo_int_up(i)-tmp_buo,small)
          ELSE
            len_scale_up(i,kz) = len_scale_up(i,kz)+str_01
          END IF
        END IF
      END DO  ! End of horizontal loop
    END DO Lnl_Upward_loop
  END DO Lnonloc_Vertical_Loop

  ! Lenght and time scales, clipping, diffusion coefficient
  DO kz = k_st, ke
    DO i = i_start, i_end
      ! Geometric-mean of "upward" and "downward" length scales
      length(i,kz) = SQRT(len_scale_dw(i,kz)*len_scale_up(i,kz))
!_nu      ! Minimum of "upward" and "downward" length scales
!_nu      length(i,kz) = MIN(len_scale_dw(i,kz),len_scale_up(i,kz))
      ! Log-layer constraint, inverse linear interpolation between the limiting scales
      ! Ad hoc tuning of length scale (see comments in 'mo_data_tkesv')
      str_01 = akt*(hhl(i,kz)-hhl(i,ke+1)) + lz0flag*akt*gz0(i)/grav
      str_02 = length(i,kz)*str_01
      str_03 = MAX(SQRT(tke(i,kz)),small)
      length(i,kz) = str_02/(length(i,kz)+str_01)
!_nu      ! Inverse linear interpolation between 'length' and the buoyancy lenght scale
!_nu      length(i,kz) = str_02/(length(i,kz)+str_01+str_02*SQRT(MAX(-bvf(i,kz),0._wp))/(c_n*str_03))
      ! Limit length scale from above by 'l_inf'
      ! and (in stable stratification) by the buoyancy lenght scale
      str_04 = MERGE(c_n*str_03/SQRT(-bvf(i,kz)), hhl(i,1), (-bvf(i,kz) > small))
      length(i,kz) = MIN(length(i,kz), l_inf, str_04)
      ! Return-to-isotropy time scale
      tau(i,kz) = length(i,kz)/(str_03*c_eps_var(i,kz))
      ! Clip 'tau' (not necessarily required; 'tau(i,kz) < small' is an exotic case)
      tau(i,kz) = MERGE(tau_ri_ref, tau(i,kz), (tau(i,kz) < small))
      ! TKE dissipation time scale
      tau_diss(i,kz) = tau(i,kz)
      ! 'tau_e' is computed after 'tau' is clipped
      tau_e(i,kz) = tau(i,kz)*tke(i,kz)
    END DO
  END DO

CASE DEFAULT Length_Time_Scales
  ! Terminate model execution

  WRITE(nameerr,*) "TKESV, turb_tkesv"
  WRITE(texterr,*) "Wrong choice of length-scale formulation (i_lengthtype)"
  CALL finish(TRIM(nameerr), TRIM(texterr))

END SELECT Length_Time_Scales

! Diffusivity at the surface
DO i = i_start, i_end
  tau_e(i,ke+1) = gz0(i)*SQRT(tke(i,ke+1))/(grav*c_eps_var(i,ke))
END DO

!---------------------------------------------------------------------------------------------------
! Algebraic equations
!---------------------------------------------------------------------------------------------------

! Note that coupling of turbulence scheme with the other physical parameterization schemes
! is not close enough and should be improved. Currently,
! the effects of SSO and horizontal velocity shear are only accounted for in the TKE equation.
! (The effects of cumulus convection are ignored at the moment.)
! This approach is clearly inconsistent. If extra "coupling" terms are added to the TKE equation,
! the respective terms must also be added to the scalar (co-)variance equations, and,
! importantly, to the dignostic expressions for the Reynolds stress and scalar fluxes.
! For example, the terms describing the effect of SSO on turulent fluxes and variances
! should appear in the stability functions and as direct source terms in the expressions for
! momentum flux components.

!---------------------------------------------------------------------------------------------------
! (theta_l, q_t) - virtual potential temperature covariances,
! dimensionless parameters used to compute stability functions and fluxes
!---------------------------------------------------------------------------------------------------

! Quantities are at half levels
DO kz = k_st, ke
  DO i = i_start, i_end
    ! Covariances with virtual potential temperature
    th_l_th_v(i,kz) = tt(i,kz)*dry_part(i,kz) + qt(i,kz)*wet_part(i,kz)
    q_t_th_v (i,kz) = qt(i,kz)*dry_part(i,kz) + qq(i,kz)*wet_part(i,kz)
!_nu    ! Gaussian interpolation between "dry" and "wet" limits
!_nu     th_l_th_v(i,kz) = tt(i,kz)*dry_part_g(i,kz) + qt(i,kz)*wet_part_g(i,kz)
!_nu     q_t_th_v (i,kz) = qt(i,kz)*dry_part_g(i,kz) + qq(i,kz)*wet_part_g(i,kz)
    ! Various dimensionless parameters
    ! Square of the product of Brent-Vaisala frequency and turbulence time scale
    N2tau2(i,kz) = tau(i,kz)*tau(i,kz)*bvf(i,kz)
    ! Square of the product of velocity shear and turbulence time scale
    S2tau2(i,kz) = tau(i,kz)*tau(i,kz)*S2(i,kz)
    ! Richardson number
    Ri(i,kz) = -bvf(i,kz)/MAX(S2(i,kz),small)
    ! Turbulence potential energy
    Pt(i,kz) = th_l_th_v(i,kz)*dry_part(i,kz) + q_t_th_v (i,kz)*wet_part(i,kz)
!_nu    ! Gaussian interpolation between "dry" and "wet" limits
!_nu     Pt(i,kz) = th_l_th_v(i,kz)*dry_part_g(i,kz) + q_t_th_v (i,kz)*wet_part_g(i,kz)
    ! Clip negative values of 'Pt', recompute 'th_l_th_v' and 'q_t_th_v'
    IF(Pt(i,kz) < small) THEN
      Pt(i,kz) = small
      ! If 'Pt" is clipped, 'th_l_th_v' and 'q_t_th_v' are adjusted assuming that
      ! the ratio between the "new" and "old" values of covariances is the same, i.e.,
      ! "q_t_th_v(new)/th_l_th_v(new) = q_t_th_v(old)/th_l_th_v(old)".
      IF(ABS(th_l_th_v(i,kz)) > small) THEN
        str_01 = th_l_th_v(i,kz)
        th_l_th_v(i,kz) = Pt(i,kz)/(dry_part(i,kz)+wet_part(i,kz)*q_t_th_v(i,kz)/str_01)
!_nu         ! Gaussian interpolation between "dry" and "wet" limits
!_nu         th_l_th_v(i,kz) = Pt(i,kz)/(dry_part_g(i,kz)+wet_part_g(i,kz)*q_t_th_v(i,kz)/str_01)
        q_t_th_v(i,kz)  = q_t_th_v(i,kz)*th_l_th_v(i,kz)/str_01
      ELSE
        th_l_th_v(i,kz) = 0._wp
        q_t_th_v(i,kz) = Pt(i,kz)/wet_part(i,kz)
!_nu         ! Gaussian interpolation between "dry" and "wet" limits
!_nu         q_t_th_v(i,kz) = Pt(i,kz)/wet_part_g(i,kz)
      END IF
    END IF
    ! Turbulence potential energy made dimensionless with TKE
    T2tau2(i,kz) = tau(i,kz)*tau(i,kz)*beta(i,kz)*beta(i,kz)*Pt(i,kz)/MAX(tke(i,kz),small)
    ! Square of Turbulence Potential Energy made dimensionless with 'S^4*l^4',
    ! or square of dimensional TPE if TKESVliht is used
    Pt(i,kz) = MERGE(length(i,kz)*length(i,kz)*beta(i,kz)*beta(i,kz)*Pt(i,kz),       &
     &               beta(i,kz)*beta(i,kz)*Pt(i,kz)*c_eps_var(i,kz)*c_eps_var(i,kz)  &
     &               / MAX(S2(i,kz)*S2(i,kz)*length(i,kz)*length(i,kz),small),       &
     &               (l_sflight))
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Buoyancy effect in the pressure term in the scalar-flux equations.
! Account (very approximately) for turbulence anisotropy
! as turbulence tends towards the two-component limit (TCL) state.
!---------------------------------------------------------------------------------------------------

IF(l_tclsflx) THEN
  ! Approximation in terms of Ri and N2tau2
  DO kz = k_st, ke
    DO i = i_start, i_end
      IF(-bvf(i,kz) > 0._wp) THEN
        ! TCL correction is applied in stable stratification
        ! Correction in terms of Ri
        str_01 = ATAN(-tclRI_shift_ts*tclRI_slope_ts)
        str_02 = (ATAN((Ri(i,kz)-tclRI_shift_ts)*tclRI_slope_ts) - str_01)/  &
         &       (pi_o_2                                         - str_01)
        ! Correction in terms of N2tau2
        ! (note that 'N2tau2' in stable stratification is negative)
        str_01 = ATAN(-tclN2tau2_shift_ts*tclN2tau2_slope_ts)
        str_03 = (ATAN((-N2tau2(i,kz)-tclN2tau2_shift_ts)*tclN2tau2_slope_ts) - str_01)/  &
         &       (pi_o_2                                                      - str_01)
        ! Take minimum value to avoid excessive Ri-dependent correction
        ! in stably stratified layers with small mean velocity shear
        str_04 = Cbt+(1._wp-Cbt)*MIN(str_02,str_03)
      ELSE
        ! No correction in neutral and unstable stratification
        str_04 = Cbt
      END IF
      c_tb(i,kz) = (1._wp-str_04)/Ctt
    END DO
  END DO
  ! Smooth 'c_tb' profile (array 'a' is used as a placeholder)
  DO kz = k_st+1, ke-1
    DO i = i_start, i_end
      a(i,kz) = 0.25_wp*c_tb(i,kz-1) + 0.5_wp*c_tb(i,kz) + 0.25_wp*c_tb(i,kz+1)
    END DO
  END DO
  DO kz = k_st+1, ke-1
    DO i = i_start, i_end
      c_tb(i,kz) = a(i,kz)
    END DO
  END DO
ELSE
  ! A constant value is used if (approximate) TCL constraint is ignored
  ! within the framework of full-fledged TKESV scheme
  ! (or the stability functions of the very light version of the TKESV scheme are utilized)
  DO kz = k_st, ke
    DO i = i_start, i_end
      c_tb(i,kz) = c_th_b
    END DO
  END DO
END IF

!---------------------------------------------------------------------------------------------------
! Stability functions
!---------------------------------------------------------------------------------------------------

StubFun_TKESV_TKE_TKESVlight: IF(.NOT.l_sflight) THEN
! Stability functions of either full-fledged TKESV scheme
! or one-equation TKE scheme are used

TKESVorTKEscheme: IF(l_tkesv) THEN
  ! Full-fledged TKESV scheme

  DO kz = k_st, ke       ! Vertical loop
  DO i = i_start, i_end  ! Horizontal loop

    ! Derived quantities
    b1 = -2._wp*H1*Ctt*Ctt*Ct1*Ct2+cn4o3*Ctt*Fu*Ri(i,kz)*(2._wp*H1+C2-2._wp*C1-1.5_wp*Ct1)
    b2 = -2._wp*Ri(i,kz)*Ctt
    b3 = -3._wp*Ctt*Ctt*(Ct1*Ct2+H2)+7._wp*Fu*Ri(i,kz)*Ctt
    b4 = 2._wp*H1*Ctt*Ctt*Ft*Ri(i,kz)
    d2 = 2._wp*Ri(i,kz)*(-Ctt*H1*Ct2+H2*Ctt-Fu*Ri(i,kz)-H1*Ctt*(2._wp*C2+D))
    d3 = 3._wp*H2*Ct1*Ct2*Ctt*Ctt-  &
     &   Fu*Ctt*Ri(i,kz)*  &
     &   (2._wp*Ct2*Cu3+4._wp*Cu3*Cu3-6._wp*Ct1*Cu3+8._wp*Cu2*Cu3-4._wp*Ct2*Cu2-3._wp*Ct1*Cu4+6._wp*Cu3*Cu4)+  &
     &   4._wp*Fu*Fu*Ri(i,kz)*Ri(i,kz)
    e2 = -3._wp*Ctt*Ft*(H2*Ctt-Fu*Ri(i,kz))
    l1 = 2._wp*(Fu*Ri(i,kz)+Ct2*H1*Ctt-C2*Ctt*(2._wp*C1+D))
    l2 = Ctt*(7._wp*Fu*Ri(i,kz)+3._wp*Ft*Ctt*Ri(i,kz)-3._wp*Ct1*Ct2*Ctt-3._wp*C2*Ctt*(2._wp*C1+D))
    m2 = 3._wp*Fu*Ft*Ctt*Ri(i,kz)*Ri(i,kz)+4._wp*Fu*Fu*Ri(i,kz)*Ri(i,kz)-2._wp*Ct2*Fu*ctt*Ri(i,kz)*(C2-2._wp*C1)- &
     &   C2*Ctt*(2._wp*C1+D)*(3._wp*Ft*Ctt*Ri(i,kz)-3._wp*Ct1*Ct2*Ctt+4._wp*Fu*Ri(i,kz))

    ! Arguments of stability functions of TKESV scheme
    x = N2tau2(i,kz)
    y = S2tau2(i,kz)
    z = T2tau2(i,kz)

    GenCase_or_FreeConv: IF(Ri(i,kz) >= Ri_freeconv) THEN
      ! General case

      ! Avoid possible division by zero
      str_01 = Qstab3(x,y)
      str_02 = str_01*QQ3(y)
      str_03 = 1._wp/SIGN(ABS(str_02)+small, str_02)
      ! Stability functions for scalars (non-regularized)
      stab_sclr   (i,kz) = str_03*Pstab3a(x,y,z)
      stab_sclr_ng(i,kz) = str_03*Pstab3b(x,y)
      ! Avoid possible division by zero
      str_03 = SIGN(ABS(str_01)+small, str_01)
      ! Stability functions for momemntum (non-regularized)
      stab_mom(i,kz) = Rstab3(x,y,z)/str_03


      ! Check if regularization is required
      lstr_1 = (stab_sclr(i,kz) < 0._wp)    .OR. (stab_sclr(i,kz) > lrg_sfreg3p0)    .OR.  &
       &       (stab_sclr_ng(i,kz) < 0._wp) .OR. (stab_sclr_ng(i,kz) > lrg_sfreg3p0) .OR.  &
       &       (stab_mom(i,kz) < 0.0_wp)    .OR. (stab_mom(i,kz) > lrg_sfreg3p0)

      ! Regularization is performed if at least one stability function is out of range
      RegularizationRequired: IF(lstr_1) THEN

        ! Compute equilibrium TKE of the level 2.p scheme
        ! Solve quibic equation for '(tau_eq*S)^(-2)',
        ! where 'tau_eq' is the TKE dissipation time scale based on the equilibrium value of the TKE
        ! Coefficients of cubic equation (note that a_coef=1)
        d_coef = Pt(i,kz)*(cc1+e2)/(-a3)
        c_coef = (cc2*Pt(i,kz)-d3+d2+b1)/(-a3)
        b_coef = (-b3+b2+a1)/(-a3)
        a_coef = 1.0_wp
        ! Coefficients of depressed cubic equation
        p_crdn = (3._wp*a_coef*c_coef - b_coef*b_coef)/(3._wp*a_coef*a_coef)
        q_crdn = (2._wp*b_coef*b_coef*b_coef-9._wp*a_coef*b_coef*c_coef+27._wp*a_coef*a_coef*d_coef)/(27._wp*a_coef*a_coef*a_coef)
        ! Discriminant
        Q_discr = (p_crdn*cn1o3)**3 + (q_crdn*0.5_wp)**2
        ! Offset
        offset = b_coef/(3._wp*a_coef)
        ! Compute roots of cubic equation as dependent on the Q_discr, p_crdn, and offset
        IF(Q_discr > csmall_ce) THEN
          ! Discriminant is positive, there is one real root
          sqrt_Q = SQRT(Q_discr)
          alpha3 = -0.5_wp*q_crdn + sqrt_Q
          beta3  = -0.5_wp*q_crdn - sqrt_Q
          alpha_c  = SIGN(ABS(alpha3)**cn1o3, alpha3)
          beta_c   = SIGN(ABS(beta3)**cn1o3, beta3)
          u_c(1) = alpha_c + beta_c - offset
          ! Complex roots are not computed, negative values are used
          u_c(2) = -1.
          u_c(3) = u_c(2)
        ELSE IF(Q_discr < -csmall_ce) THEN
          ! Discriminant is negative (coefficient p in depressed equation is also negative),
          ! there are three real roots
          fctr    = SQRT(-4._wp*cn1o3*p_crdn)
          cos_arg = cn1o3*ACOS(-0.5_wp*q_crdn*SQRT(-27._wp/(p_crdn*p_crdn*p_crdn)))
          u_c(1) = fctr*COS(cos_arg) - offset
          u_c(2) = -fctr*COS(cos_arg+pi_o_3) - offset
          u_c(3) = -fctr*COS(cos_arg-pi_o_3) - offset
        ELSE IF(ABS(p_crdn) > csmall_ce) THEN
          ! Discriminant is zero, and coefficient p in depressed equation is non-zero,
          ! there are three real roots two of which are equal
          u_c(3) = 3._wp*q_crdn/p_crdn
          u_c(2) = -0.5_wp*u_c(3) - offset
          u_c(1) = u_c(3) - offset
          u_c(3) = u_c(2)
        ELSE IF(ABS(p_crdn) <= csmall_ce) THEN
          ! Discriminant is zero and coefficient p is also zero,
          ! there are three equal real roots
          u_c(1) = -offset
          u_c(2) = u_c(1)
          u_c(3) = u_c(1)
        ELSE
          ! No solution at all is found, set all three roots to a negative value
          u_c(1) = -1.
          u_c(2) = u_c(1)
          u_c(3) = u_c(1)
        END IF
        ! Chose a maximum positive root (that corresponds to maximum equilibrium TKE)
        str_01 = MAXVAL(u_c, MASK=(u_c > 0._wp))
        ! Clip solution
        str_02 = MAX(str_01, small)
        ! Equilibrium TKE of the level 2.p scheme limited from below
        tke2(i,kz) = MAX(tkemin_ts, str_02*length(i,kz)*length(i,kz)*S2(i,kz)/(c_eps_var(i,kz)*c_eps_var(i,kz)))

        ! Ratio of TKE to equilibrium TKE
        alpha_rat = tke(i,kz)/tke2(i,kz)

        ! Compute regularized stability functions as needed
        IF(alpha_rat < 1._wp) THEN
          ! Recompute arguments with due regard for 'alpha_rat'
          x = N2tau2(i,kz)*alpha_rat
          y = S2tau2(i,kz)*alpha_rat
          z = T2tau2(i,kz)*alpha_rat*alpha_rat
          ! Avoid possible division by zero
          str_01 = SQRT(alpha_rat)
          str_02 = Qstab3(x,y)
          str_03 = str_02*QQ3(y)
          str_04 = str_01/SIGN(ABS(str_03)+small, str_03)
          ! Regularized stability functions for scalars
          stab_sclr   (i,kz) = str_04*Pstab3a(x,y,z)
          stab_sclr_ng(i,kz) = str_04*Pstab3b(x,y)
          ! Avoid possible division by zero
          str_04 = str_01/SIGN(ABS(str_02)+small, str_02)
          ! Regularized stability functions for momentum
          stab_mom(i,kz) = str_04*Rstab3(x,y,z)
        END IF

      END IF RegularizationRequired

    ELSE GenCase_or_FreeConv
      ! Convection with vanishing wind shear

      ! Non-regularized stability functions for momentum and scalars
      str_01 = 1._wp - (cn4o3*Fu/Ctt)*N2tau2(i,kz)
      ! Avoid possible division by zero
      str_02 = SIGN(ABS(str_01)+small, str_01)
      ! Stability functions for scalars in the free-convection asymptotic limit
      stab_sclr   (i,kz) = (cn2o3 + cn4o3*Fu*Ft*T2tau2(i,kz))/(Ctt*str_02)
      stab_sclr_ng(i,kz) = Ft
      ! Avoid possible division by zero
      str_01 = Qstab3(x,y)
      str_02 = SIGN(ABS(str_01)+small, str_01)
      ! Stability function for momentum
      ! Note that a general expression is used, although an asymtotic expression is used for scalars
      stab_mom(i,kz) = Rstab3(x,y,z)/str_02
      ! Check if regularization is required
      lstr_1 = (stab_sclr(i,kz) > lrg_sfreg3p0) .OR. (stab_sclr(i,kz) < 0.0_wp) .OR.  &
       &       (stab_mom(i,kz) > lrg_sfreg3p0) .OR. (stab_mom(i,kz) < 0.0_wp)
      IF(lstr_1) THEN
        ! Equilibrium TKE of the level 2.p scheme
        str_01 = (cn2o3 + cn4o3*Fu)/(Ctt*c_eps_var(i,kz)*c_eps_var(i,kz))
        str_02 = beta(i,kz)*beta(i,kz)*(th_l_th_v(i,kz)*dry_part(i,kz) + q_t_th_v (i,kz)*wet_part(i,kz))
!_nu        ! Gaussian interpolation between "dry" and "wet" limits
!_nu        str_02 = beta(i,kz)*beta(i,kz)*(th_l_th_v(i,kz)*dry_part_g(i,kz) + q_t_th_v (i,kz)*wet_part_g(i,kz))
        str_03 = length(i,kz)*length(i,kz)*bvf(i,kz)*bvf(i,kz)
        str_04 = 0.5_wp*str_01*length(i,kz)*length(i,kz)*bvf(i,kz)*  &
         &       (1._wp + SQRT(1._wp + 4._wp*Ft*str_02/(c_eps_var(i,kz)*c_eps_var(i,kz)*str_01*str_01*str_03)))
        tke2(i,kz) = MERGE(tkemin_ts, str_04, (str_04 < tkemin_ts))
        ! Ratio of TKE to equilibrium TKE
        alpha_rat = tke(i,kz)/tke2(i,kz)
        IF(alpha_rat < 1._wp) THEN
          ! Recompute arguments
          x = N2tau2(i,kz)*alpha_rat
          y = S2tau2(i,kz)*alpha_rat
          z = T2tau2(i,kz)*alpha_rat*alpha_rat
          str_01 = SQRT(alpha_rat)
          ! Regularized stability function for scalars
          str_02 = 1._wp - (cn4o3*Fu/Ctt)*x
          ! Avoid possible division by zero
          str_03 = SIGN(ABS(str_02)+small, str_02)
          stab_sclr   (i,kz) = str_01*(cn2o3 + cn4o3*Fu*Ft*z)/(Ctt*str_03)
          stab_sclr_ng(i,kz) = str_01*Ft
          ! Regularized stability function for momentum
          ! Avoid possible division by zero
          str_02 = Qstab3(x,y)
          str_03 = SIGN(ABS(str_02)+small, str_02)
          stab_mom(i,kz) = str_01*Rstab3(x,y,z)/str_03
        END IF
      END IF

    END IF GenCase_or_FreeConv

  END DO  ! End of horizontal loop
  END DO  ! End of vertical loop

ELSE TKESVorTKEscheme
  ! One-equation TKE scheme

  DO kz = k_st, ke       ! Vertical loop
  DO i = i_start, i_end  ! Horizontal loop

    ! Derived quantities
    b1 = -2._wp*H1*Ctt*Ctt*Ct1*Ct2+cn4o3*Ctt*Fu*Ri(i,kz)*(2._wp*H1+C2-2._wp*C1-1.5_wp*Ct1)
    b2 = -2._wp*Ri(i,kz)*Ctt
    b3 = -3._wp*Ctt*Ctt*(Ct1*Ct2+H2)+7._wp*Fu*Ri(i,kz)*Ctt
    b4 = 2._wp*H1*Ctt*Ctt*Ft*Ri(i,kz)
    d2 = 2._wp*Ri(i,kz)*(-Ctt*H1*Ct2+H2*Ctt-Fu*Ri(i,kz)-H1*Ctt*(2._wp*C2+D))
    d3 = 3._wp*H2*Ct1*Ct2*Ctt*Ctt-  &
     &   Fu*Ctt*Ri(i,kz)*  &
     &   (2._wp*Ct2*Cu3+4._wp*Cu3*Cu3-6._wp*Ct1*Cu3+8._wp*Cu2*Cu3-4._wp*Ct2*Cu2-3._wp*Ct1*Cu4+6._wp*Cu3*Cu4)+  &
     &   4._wp*Fu*Fu*Ri(i,kz)*Ri(i,kz)
    e2 = -3._wp*Ctt*Ft*(H2*Ctt-Fu*Ri(i,kz))
    l1 = 2._wp*(Fu*Ri(i,kz)+Ct2*H1*Ctt-C2*Ctt*(2._wp*C1+D))
    l2 = Ctt*(7._wp*Fu*Ri(i,kz)+3._wp*Ft*Ctt*Ri(i,kz)-3._wp*Ct1*Ct2*Ctt-3._wp*C2*Ctt*(2._wp*C1+D))
    m2 = 3._wp*Fu*Ft*Ctt*Ri(i,kz)*Ri(i,kz)+4._wp*Fu*Fu*Ri(i,kz)*Ri(i,kz)-2._wp*Ct2*Fu*ctt*Ri(i,kz)*(C2-2._wp*C1)- &
     &   C2*Ctt*(2._wp*C1+D)*(3._wp*Ft*Ctt*Ri(i,kz)-3._wp*Ct1*Ct2*Ctt+4._wp*Fu*Ri(i,kz))

    ! Arguments of stability functions of one-equation TKE scheme
    x = N2tau2(i,kz)
    y = S2tau2(i,kz)
    Gm2(i,kz) = (a1-l2-k1*Ri(i,kz)-SQRT((l2+k1*Ri(i,kz)-a1)*(l2+k1*Ri(i,kz)-a1)-  &
     &           4._wp*k2*(m2+l1*Ri(i,kz)-b1-b4)))/(2._wp*(m2+l1*Ri(i,kz)-b1-b4))
    ! Clip Gm2
    Gm2(i,kz) = MERGE(1.0E+10_wp, Gm2(i,kz), (Ri(i,kz)>0.95_wp))
    ! Stability functions for scalars (non-regularized)
    stab_sclr(i,kz) = Pstab2_5(x,y)/Qstab2_5(x,y)
    stab_sclr_ng(i,kz) = 0._wp
    ! Stability function for momentum (non-regularized)
    stab_mom(i,kz) = Rstab2_5(x)/Qstab2_5(x,y)
    ! Equilibrium TKE of the level 2 scheme
    tke2(i,kz) = length(i,kz)*length(i,kz)*S2(i,kz)/(Gm2(i,kz)*c_eps_var(i,kz)*c_eps_var(i,kz))
    ! Regularize stability functions for scalars as needed
    IF(y > Gm2(i,kz) .AND. Gm2(i,kz) > 0._wp) THEN  ! H&L, 1988
      x = -Ri(i,kz)*Gm2(i,kz)
      y = Gm2(i,kz)
      stab_sclr(i,kz) = Pstab2_5(x,y)/Qstab2_5(x,y)
      stab_sclr(i,kz) = stab_sclr(i,kz)*Gm2(i,kz)/(MAX(S2tau2(i,kz),small))
    END IF
    ! Regularize stability function for momentum as needed
    IF(tke(i,kz) < tke2(i,kz) .AND. Gm2(i,kz) > 0._wp) THEN  ! H&L, 1988
      x = -Ri(i,kz)*Gm2(i,kz)
      y = Gm2(i,kz)
      stab_mom(i,kz) = Rstab2_5(x)/Qstab2_5(x,y)*SQRT(tke(i,kz)/tke2(i,kz))
    END IF
    ! Clip stability function for momentum
    lstr_1 = (stab_mom(i,kz) < 0._wp) .OR. (stab_mom(i,kz) > lrg_stbfnc2p5)
    stab_mom(i,kz) = MERGE(c_u, stab_mom(i,kz), lstr_1)


  END DO  ! End of horizontal loop
  END DO  ! End of vertical loop

END IF TKESVorTKEscheme

! Clip stability functions of the TKESV scheme
Clip_SF_TKESV: IF(l_tkesv) THEN

  DO kz = k_st, ke       ! Vertical loop
  DO i = i_start, i_end  ! Horizontal loop

    ! Limit the momentum stability function from above
    stab_mom(i,kz) = MIN(stab_mom(i,kz), lrg_stbfnc3p0)

    ! Check stability functions
    lstr_1 = (stab_sclr(i,kz) < 0._wp)    .OR. (stab_sclr(i,kz) > lrg_stbfnc3p0)    .OR.  &
     &       (stab_sclr_ng(i,kz) < 0._wp) .OR. (stab_sclr_ng(i,kz) > lrg_stbfnc3p0) .OR. &
     &       (stab_mom(i,kz) < 0.0_wp)
    ! Recompute stability functions if at least one function is out of range
    IF(lstr_1) THEN
      ! Recompute and limit potential energy
      Pt(i,kz) = th_l_th_v(i,kz)*dry_part(i,kz) + q_t_th_v(i,kz)*wet_part(i,kz)
      Pt(i,kz) = MAX(Pt(i,kz), ctlmin_ts)
      T2tau2(i,kz) = tau(i,kz)*tau(i,kz)*beta(i,kz)*beta(i,kz)*Pt(i,kz)/MAX(tke(i,kz),small)
      ! Arguments of non-regularized stability functions
      x = N2tau2(i,kz)
      y = S2tau2(i,kz)
      z = T2tau2(i,kz)
      ! Avoid possible division by zero
      str_01 = Qstab3(x,y)
      str_02 = str_01*QQ3(y)
      str_03 = 1._wp/SIGN(ABS(str_02)+small, str_02)
      ! Non-regularized stability functions for scalars
      stab_sclr   (i,kz) = str_03*Pstab3a(x,y,z)
      stab_sclr_ng(i,kz) = str_03*Pstab3b(x,y)
      ! Avoid possible division by zero
      str_03 = SIGN(ABS(str_01)+small, str_01)
      ! Non-regularized stability functions for momentum
      stab_mom(i,kz) = Rstab3(x,y,z)/str_03
      ! Ratio of TKE to equilibrium TKE
      alpha_rat = tke(i,kz)/tke2(i,kz)
      ! Check if regularization is required
      IF(alpha_rat < 1._wp) THEN
        ! Arguments of regularized stability functions
        x = N2tau2(i,kz)*alpha_rat
        y = S2tau2(i,kz)*alpha_rat
        z = T2tau2(i,kz)*alpha_rat*alpha_rat
        ! Avoid possible division by zero
        str_01 = SQRT(alpha_rat)
        str_02 = Qstab3(x,y)
        str_03 = str_02*QQ3(y)
        str_04 = str_01/SIGN(ABS(str_03)+small, str_03)
        ! Regularized stability functions for scalars
        stab_sclr   (i,kz) = str_04*Pstab3a(x,y,z)
        stab_sclr_ng(i,kz) = str_04*Pstab3b(x,y)
        ! Avoid possible division by zero
        str_04 = str_01/SIGN(ABS(str_02)+small, str_02)
        ! Regularized stability functions for momentum
        stab_mom(i,kz) = str_04*Rstab3(x,y,z)
      END IF
    END IF

    ! If ill-behaviour is still encountered, set stability functions to constant values
    IF((stab_sclr(i,kz) < 0._wp)    .OR. (stab_sclr(i,kz) > lrg_stbfnc3p0) .OR.  &
     & (stab_sclr_ng(i,kz) < 0._wp) .OR. (stab_sclr_ng(i,kz) > lrg_stbfnc3p0)) THEN
      stab_sclr   (i,kz) = c_t
      stab_sclr_ng(i,kz) = c_tb(i,kz)
    END IF
    lstr_1 = (stab_mom(i,kz) < 0.0_wp) .OR. (stab_mom(i,kz) > lrg_stbfnc3p0)
    stab_mom(i,kz) = MERGE(c_u, stab_mom(i,kz), lstr_1)

  END DO  ! End of horizontal loop
  END DO  ! End of vertical loop

END IF Clip_SF_TKESV

ELSE StubFun_TKESV_TKE_TKESVlight

  ! Stability functions of the light version of the TKESV scheme are used
  CALL stabfun_tkesv_light(ie, ke, k_st, i_start, i_end,                                       &
   &                       c_eps_var(:,:), tke(:,:), length(:,:), S2(:,:), bvf(:,:), Pt(:,:),  &
   &                       tke2(:,:), stab_mom(:,:), stab_sclr(:,:), stab_sclr_ng(:,:))

END IF StubFun_TKESV_TKE_TKESVlight

!---------------------------------------------------------------------------------------------------
! Vertical fluxes of scalars
!---------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end

    ! Compute minimum diffusion coefficients in the same way as in the ICON one-equation scheme
    Kmin_tropstrat: IF(l_tkmintro .OR. l_tkminstr) THEN
      ! Quantities required for both troposphere and stratosphere
      IF(gz0(i) < 0.01_wp .AND. l_pat(i) > 0._wp) THEN
        ! Low roughness (e.g., glaciers)
        fakt=MIN( 1._wp, tkred_sfc(i)*4.e-3_wp*(hhl(i,kz)-hhl(i,ke+1)) )
        ! Low-level reduction factor
        fakt2=MIN( 1._wp, tkred_sfc_h(i)*tkred_sfc(i)*4.e-3_wp*(hhl(i,kz)-hhl(i,ke+1)) )
      ELSE
        fakt=MIN( 1._wp, tkred_sfc(i)*(0.25_wp+7.5e-3_wp*(hhl(i,kz)-hhl(i,ke+1))))
        fakt2=MIN(1._wp, tkred_sfc_h(i)*tkred_sfc(i)*(0.25_wp+7.5e-3_wp*(hhl(i,kz)-hhl(i,ke+1))))
      END IF
      xri(i,kz) = EXP( (2._wp/3._wp)*LOG(MAX(S2(i,kz),1.e-6_wp)/MAX(-bvf(i,kz),1.e-5_wp) ) )
      fakt=MIN( 2.5_wp, MAX( 0.01_wp, fakt*xri(i,kz) ) )
      fakt2=MIN( 2.5_wp, MAX( 0.01_wp, fakt2*xri(i,kz) ) )
      val1(i,kz)=tkmmin*fakt; val2(i,kz)=tkhmin*fakt2
      ! Minimum diffusion coefficients in the stratosphere
      lstr_1 = tkhmin_strat>0._wp .OR. tkmmin_strat>0._wp
      Kmin_strat: IF(l_tkminstr .AND. lstr_1) THEN
        ! Transition zone between 12.5 km and 17.5 km
        fakt = MIN( 1._wp, 2.e-4_wp*MAX( 0._wp, hhl(i,kz) - 12500._wp ) )
        x4  = 1._wp-1._wp/3._wp*trop_mask(i)*MIN(1._wp, 2.e-4_wp*MAX(0._wp, 22500._wp-hhl(i,kz)) )
        x4i = 1._wp-2._wp/3._wp*innertrop_mask(i)*MIN(1._wp, 2.e-4_wp*MAX(0._wp, 27500._wp-hhl(i,kz)) )
        fakt = fakt*MIN( x4*1.5_wp, MAX( 0.25_wp, SQRT(xri(i,kz)) ) )
        val1(i,kz)=MAX( val1(i,kz), tkmmin_strat*MIN(x4,x4i)*fakt ) ; val2(i,kz)=MAX( val2(i,kz), tkhmin_strat*x4*fakt )
      END IF Kmin_strat
      ! Minimum diffusion coefficients are applied in the stratosphere only
      Kmin_strat_notrop: IF(.NOT. l_tkmintro) THEN
        ! Smooth transition between 12.5 km and 17.5 km,
        ! 'val1' and 'val2' are set to small values below 12.5 km
        ! ("reference" molecular diffusion coefficients of air)
        val1(i,kz)=MAX(fakt*val1(i,kz), val1_small)
        val2(i,kz)=MAX(fakt*val2(i,kz), val2_small)
      END IF Kmin_strat_notrop
    ! Minimum diffusion coefficients are applied neither in the troposphere nor in the stratosphere
    ELSE Kmin_tropstrat
      ! Set minimum diffusion coefficients at all levels to small values
      ! ("reference" molecular diffusion coefficients of air)
      val1(i,kz)=val1_small
      val2(i,kz)=val2_small
    END IF Kmin_tropstrat

    ! Ad hoc tuning for ICON global (c/o EM)
    ! (may not be needed with the stability functions of TKESVlight)
    stab_sclr(i,kz) = MERGE(2._wp*stab_sclr(i,kz), stab_sclr(i,kz), (Ri(i,kz) < 0._wp))

    ! Eddy diffusivity for mean scalars (gradient part of the expressions for scalar fluxes)
    diff_sclr(i,kz) = tau_e(i,kz)*stab_sclr(i,kz)
    ! Buoyancy-dependent factor (non-gradient part of the expressions for scalar fluxes)
    buo_factor(i,kz) = -(c_tb(i,kz)/c_th_b)*stab_sclr_ng(i,kz)*tau(i,kz)*beta(i,kz)
    ! Limit eddy diffusivity for mean scalars with minimum diffusivity
    diff_sclr(i,kz) = MAX(diff_sclr(i,kz), val2(i,kz))
    ! Vertical flux of liquid water potential temperature
    w_th_l(i,kz) = -diff_sclr(i,kz)*grad_th_l(i,kz) + buo_factor(i,kz)*th_l_th_v(i,kz)
    ! Vertical flux of total water content
    w_q_t (i,kz) = -diff_sclr(i,kz)*grad_q_t(i,kz) + buo_factor(i,kz)*q_t_th_v(i,kz)
    ! Vertical flux of virtual potential temperature
    w_th_v (i,kz) = w_th_l(i,kz)*dry_part(i,kz) + w_q_t(i,kz)*wet_part(i,kz)

  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Non-gradient parts of the vertical fluxes of the model variables
! (note that either the TKESV-scheme quasi-conservative variables,
! or the host-model non-conservative variables are used)
!---------------------------------------------------------------------------------------------------

! 'buo' is at half levels including the lowermost level, i.e., the surface
DO n = 1, nmeanscal
  DO kz = k_st, ke+1
    DO i = i_start, i_end
      buo(i,kz,n) = 0._wp
    END DO
  END DO
END DO

! 'buo' is at half levels
DO kz = k_st, ke
  DO i = i_start, i_end
!_nu    ! 'q_l_sgs' is used here that is computed with due regard for the fractional cloudiness
!_nu    str_01 = q_l_sgs(i,kz)+(q_l_sgs(i,kz-1)-q_l_sgs(i,kz))*hwght(i,kz)
    str_01 = qc(i,kz)+(qc(i,kz-1)-qc(i,kz))*hwght(i,kz)
    cld_factor = MERGE(0._wp, 1._wp, (str_01 < small))
    ! Liquid water potential temperature (quasi-conservative variable)
    buo(i,kz,nt) = buo_factor(i,kz)*th_l_th_v(i,kz)
    IF(l_qtprog) THEN
      ! Total water specific humidiy (quasi-conservative variable)
      buo(i,kz,nqv) = buo_factor(i,kz) *q_t_th_v(i,kz)
    ELSE
      ! Specific humidiy (non-conservative variable)
      buo(i,kz,nqv) = buo_factor(i,kz)*(q_t_th_v(i,kz)*(Q_th_hl(i,kz)-cld_factor)  &
       &            + cld_factor*P_th_hl(i,kz)*th_l_th_v(i,kz))/Q_th_hl(i,kz)
      ! Specific cloud water content (non-conservative variable)
      buo(i,kz,nqc) = cld_factor*buo_factor(i,kz)*(q_t_th_v(i,kz)  &
       &            - P_th_hl(i,kz)*th_l_th_v(i,kz))/Q_th_hl(i,kz)
    END IF
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Divergences of the non-gradient parts of the vertical fluxes of the model variables
!---------------------------------------------------------------------------------------------------

! DO loop over variables is from 'nt' through 'nqc' if non-conservative variables 'qv'and 'qc' are used.
! If quasi-conservative variable 'q_t' is used, the loop should be from 'nt' through 'nqv'.
! 'div_buo' is at half levels
istr_1 = MERGE(nqv, nqc, l_qtprog)
DO n = nt, istr_1
  DO kz = k_st, ke
    DO i = i_start, i_end
      div_buo(i,kz,n) = (buo(i,kz,n)-buo(i,kz+1,n))/(hhl(i,kz)-hhl(i,kz+1))
    END DO
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Components of Reynolds stress tensor
!---------------------------------------------------------------------------------------------------

!---------------------------------------------------------------------------------------------------
! Non-diagonal Reynolds-stress components, diffussion coefficient for mean velocity
!---------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    ! Ad hoc tuning for ICON global (c/o EM)
    ! (may not be needed with the stability functions of TKESVlight)
    stab_mom(i,kz) = MERGE(0.4_wp*stab_mom(i,kz), stab_mom(i,kz), (Ri(i,kz) > 0._wp))
    ! Eddy diffusivity
    str_01 = tau_e(i,kz)*stab_mom(i,kz)
    ! Limit eddy diffusivity by minimum diffusion coefficient
    tkvm(i,kz) = MAX(val1(i,kz), str_01)
    u_w(i,kz) = -tkvm(i,kz)*grad_u(i,kz)
    v_w(i,kz) = -tkvm(i,kz)*grad_v(i,kz)
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Diffusion coefficients for second-order (and third-order) moments, down-gradient approximation
!---------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    ! Diffusion coefficients for TKE and scalar (co)variances are at full levels
    str_01 = 0.5_wp*(tau_e(i,kz) + tau_e(i,kz+1))
    diff_tke(i,kz) = c_e  * str_01
    diff_sv (i,kz) = c_t2 * str_01
  END DO
END DO

DO i = i_start, i_end
  ! Diffusion coefficients at 'k_st-1' are set equal to diffusion coefficients at 'k_st'
  diff_tke(i,k_st-1) = diff_tke(i,k_st)
  diff_sv (i,k_st-1) = diff_sv (i,k_st)
END DO

!---------------------------------------------------------------------------------------------------
! Prognostic equations
!---------------------------------------------------------------------------------------------------

! Initialize arrays
DO kz = 1, ke
  DO i = i_start, i_end
    a(i,kz) = 0.0_wp
    b(i,kz) = 0.0_wp
    c(i,kz) = 0.0_wp
    f(i,kz) = 0.0_wp
  END DO
  DO n = 1, numvar
    DO i = i_start, i_end
      output_field(i,kz,n) = 0.0_wp
    END DO
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Setup of prognostic equation for TKE
!---------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    input_field(i,kz,ntke) = tke(i,kz)
    source(i,kz,ntke) = -u_w(i,kz)*grad_u(i,kz)-v_w(i,kz)*grad_v(i,kz)-beta(i,kz)*w_th_v(i,kz)
    lin_term (i,kz,ntke) = -1._wp /tau_diss(i,kz)
    ! Diffusion coefficient for TKE is computed above
  END DO
END DO

! Add TKE source due to SSO effects (undefined at the uppermost level)
TKE_src_sso: IF(l_tkessso) THEN
  DO kz = k_st, ke
    DO i = i_start, i_end
      vel1 = -(ut_sso(i,kz)  *u(i,kz  )+vt_sso(i,kz)  *v(i,kz  ))*dp0(i,kz-1)
      vel2 = -(ut_sso(i,kz-1)*u(i,kz-1)+vt_sso(i,kz-1)*v(i,kz-1))*dp0(i,kz)
      str_01 = MAX(0._wp, (vel1+vel2)/(dp0(i,kz-1)+dp0(i,kz)))
      source(i,kz,ntke) = source(i,kz,ntke) + str_01
    END DO
  END DO
END IF TKE_src_sso

! N.B. TKE source due to cumulus convection is currently not accounted for
! (this is commensurate with the operational ICON setting at DWD).
! Coupling with the convection scheme may be considered in the future
! but a pnysically sound coupling concept should be developed.
! Note also that 'ut_sso' and 'vt_sso' contain non-orographic GWD momentum tendency
! only if TKE dissipative heating is calculated within turbulence scheme ('ltmpcor=.TRUE.).

! Add TKE source due to horizontal velocity shear
TKE_src_hor_shr: IF(l_tkeshshr) THEN
  DO kz = k_st, ke
    DO i = i_start, i_end
      a_hshr =  2.00_wp
      sm_0   = (b_m-d_4/d_m)/d_2
      fakt   = 1._wp/(2._wp*sm_0)**2
      wert   = a_hshr*akt*0.5_wp
      lay    = wert*l_hori(i)
      x4i    = MIN( 1._wp, 0.5e-3_wp*(hhl(i,kz)-hhl(i,ke+1)) )
      x4     = 3._wp*x4i**2 - 2._wp*x4i**3                   ! low-level reduction factor
      xri(i,kz) = EXP( (2._wp/3._wp)*LOG(MAX(S2(i,kz),1.e-6_wp)/MAX(-bvf(i,kz),1.e-5_wp) ) )
      hor_scale = lay*MIN( 5.0_wp, MAX( 0.01_wp, x4*xri(i,kz) ))/MAX(1._wp,0.2_wp*tke(i,kz))  ! new by MR
      wert=fakt*hdiv(i,kz)
      shv=hor_scale*(SQRT(wert**2+hdef2(i,kz))-wert)
      str_01 = shv**3/hor_scale
      source(i,kz,ntke) = source(i,kz,ntke) + str_01 + hdef2(i,kz)*tkvm(i,kz)
      ! Save TKE source due to horizontal velocity shear for output
      IF(PRESENT(tket_hshr)) THEN
        tket_hshr(i,kz) = str_01
      END IF
    END DO
  END DO
END IF TKE_src_hor_shr

! Boundary conditions for the TKE
DO i = i_start, i_end
!_nu  ! Neumann b.c. at the surface, vertical gradient (flux) of TKE is set to zero
!_nu  lower(i,ntke) = 0._wp
  ! "Constant" that relates the TKE with the square of the surface friction velocity.
  str_01 = c_eps_var(i,ke)**(-cn2o3)
  ! Dirichlet b.c. at the surface, TKE is set proportional to the square of the surface friction velocity
  ! and is limited from below by the TKE computed within the surface-layer scheme;
  ! this limitation helps to avoid zero TKE at the surface at low winds, e.g., in the regime of free convection.
  lower(i,ntke) = MAX(tke(i,ke+1), str_01*SQRT(umfl_s(i)*umfl_s(i)+vmfl_s(i)*vmfl_s(i))/rho_hl(i,ke+1))
  ! Dirichlet upper b.c., TKE is set to its minimum value;
  ! this b.c. effectivelty prevents accumulation of TKE near the level 'k_st'.
  upper(i,ntke) = tkemin_ts
END DO

!---------------------------------------------------------------------------------------------------
! Setup of prognostic equation for the liquid water potential temperature variance
!---------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    input_field(i,kz,ntt) = tt(i,kz)
    source(i,kz,ntt) = -2._wp*w_th_l(i,kz)*grad_th_l(i,kz)
    lin_term(i,kz,ntt) = -1._wp/(r_tau(i,kz)*tau_diss(i,kz))
    ! Diffusion coefficient for 'tt' is computed above
  END DO
END DO

DO i = i_start, i_end
  ! Robin b.c. at the surface is used that is consistent with the tile approach (note the sign)
  lower(i,ntt) = -lbc_tt(i)/(cpd*rho_hl(i,ke+1))
  ! Dirichlet upper b.c., 'tt' is set to its minimum value;
  ! this b.c. effectivelty prevents accumulation of 'tt' near the level 'k_st'.
  upper(i,ntt) = small
END DO

!---------------------------------------------------------------------------------------------------
! Setup of prognostic equation
! for the total water content - liquid water potential temperature covariance
!---------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    input_field(i,kz,nqt) = qt(i,kz)
    source  (i,kz,nqt) = -w_th_l(i,kz)*grad_q_t(i,kz)-w_q_t(i,kz)*grad_th_l(i,kz)
    lin_term(i,kz,nqt) = -1._wp/(r_tau(i,kz)*tau_diss(i,kz))
    ! Diffusion coefficient for 'qt' is computed above
  END DO
END DO

DO i = i_start, i_end
  ! Robin b.c. at the surface is used that is consistent with the tile approach (note the sign)
  lower(i,nqt) = -lbc_tq(i)/rho_hl(i,ke+1)-lbc_qt(i)/(cpd*rho_hl(i,ke+1)*rho_hl(i,ke+1))
  ! Dirichlet upper b.c., 'qt' is set to zero;
  ! this b.c. effectivelty prevents accumulation of 'qt' near the level 'k_st'.
  upper(i,nqt) = 0._wp
END DO

!----------------------------------------------------------------------------------------------------------------
! Setup of prognostic equation for the total water content variance
!----------------------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    input_field(i,kz,nqq) = qq(i,kz)
    source  (i,kz,nqq) = -2._wp*w_q_t(i,kz)*grad_q_t(i,kz)
    lin_term(i,kz,nqq) = -1._wp/(r_tau(i,kz)*tau_diss(i,kz))
    ! Diffusion coefficient for 'qq' is computed above
  END DO
END DO

DO i = i_start, i_end
  ! Robin b.c. at the surface is used that is consistent with the tile approach (note the sign)
  lower(i,nqq) = -lbc_qq(i)/(rho_hl(i,ke+1)*rho_hl(i,ke+1))
  ! Dirichlet upper b.c., 'qq' is set to its minimum value;
  ! this b.c. effectivelty prevents accumulation of 'qq' near the level 'k_st'.
  upper(i,nqq) = small
END DO

!---------------------------------------------------------------------------------------------------
! Setup of the prognostic equation for mean liquid water potential temperature
!---------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    input_field(i,kz,nt) = th_l(i,kz)
    source(i,kz,nt) = -div_buo(i,kz,nt)
    lin_term(i,kz,nt) = 0._wp
    ! Diffusion coefficient for mean temperature is computed below (using updated TKE)
  END DO
END DO

DO i = i_start, i_end
  ! Neumann b.c. at the surface
  ! (note that the Exner function is needed as the lower b.c. is for the potential temperature)
  lower(i,nt) = -shfl_s(i)/(cpd*rho_hl(i,ke+1)*EXP(rd_o_cpd*LOG(ps(i)/p0ref)))
!_nu  ! Robin b.c. at 'k_st', total (gradient + non-gradient) 'th_l' flux is zero
!_nu  upper(i,nt) = -buo(i,k_st,nt)
  ! Dirichlet upper b.c. using values at 'k_st-1' where 'th_l' is not modified by turbulence
  upper(i,nt) = th_l(i,k_st-1)
END DO

!---------------------------------------------------------------------------------------------------
! Setup of the prognostic equation for mean total water content
! or for mean specific humidity
!---------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    ! Use 'q_t' or 'qv' as dependent on 'l_qtprog'
    input_field(i,kz,nqv) = MERGE(q_t(i,kz), qv(i,kz), l_qtprog)
    source(i,kz,nqv) = -div_buo(i,kz,nqv)
    lin_term(i,kz,nqv) = 0._wp
    ! Diffusion coefficient for mean specific humidity or mean total water content is computed below (using updated TKE)
  END DO
END DO

DO i = i_start, i_end
  ! Neumann b.c. at the surface
  lower(i,nqv) = -qvfl_s(i)/rho_hl(i,ke+1)
!_nu  ! Robin b.c. at 'k_st', total (gradient + non-gradient) 'qv' flux is zero
!_nu  upper(i,nqv) = -buo(i,k_st,nqv)
  ! Dirichlet upper b.c. using values at 'k_st-1' where 'q_t' is not modified by turbulence
  upper(i,nqv) = q_t(i,k_st-1)
END DO

!---------------------------------------------------------------------------------------------------
! Setup of the prognostic equation for specific cloud water content
!---------------------------------------------------------------------------------------------------

! Prognostic equation for 'qc' is only used if computations are performed in terms of
! non-conservative variables 'qv' and 'qc'

IF(.NOT.l_qtprog) THEN

  ! Clouds are considred up to the level 'k_st_cld'
  DO kz = k_st_cld, ke
    DO i = i_start, i_end
      input_field(i,kz,nqc) = qc(i,kz)
      source(i,kz,nqc) = -div_buo(i,kz,nqc)
      lin_term(i,kz,nqc) = 0._wp
      ! Diffusion coefficient for mean specific cloud water content is computed below (using updated TKE)
    END DO
  END DO

  DO i = i_start, i_end
    ! Neumann b.c. at the surface, 'qc' gradient is zero
    lower(i,nqc) = 0._wp
!_nu    ! Robin b.c. at 'k_st_cld', total (gradient + non-gradient) 'qv' flux is zero
!_nu    upper(i,nqc) = -buo(i,k_st_cld,nqc)
    ! Dirichlet upper b.c. using values at 'k_st_cld-1' where 'qc' is not modified by turbulence
    upper(i,nqc) = qc(i,k_st_cld-1)
  END DO

END IF

!---------------------------------------------------------------------------------------------------
! Setup of prognostic equation for U-component of mean velocity
!---------------------------------------------------------------------------------------------------

! Note that the mean velocity is not necessarily zero at the surface
! (e.g., the mean velocity is non-zero at the atmosphere-ocean interface).
! This fact should be accounteed for in the computation of the surface momentum flux.

DO kz = k_st, ke
  DO i = i_start, i_end
    input_field(i,kz,nu) = u(i,kz)
    source(i,kz,nu) = 0._wp
    lin_term(i,kz,nu) = 0._wp
    ! Diffusion coefficient for mean velocity is computed below (using updated TKE)
  END DO
END DO

DO i = i_start, i_end
  ! Dirichlet b.c. at the surface for mean wind as in operational ICON
  lower(i,nu) = 0._wp
!_nu  ! Neumann b.c. at the surface
!_nu  lower(i,nu) = -umfl_s(i)/rho_hl(i,ke+1)
! Dirichlet upper b.c. using 'u' at 'kz=k_st-1' where 'u' is not modified by turbulence
  upper(i,nu) = u(i,k_st-1)
END DO

!---------------------------------------------------------------------------------------------------
! Setup of prognostic equation for V-component of mean velocity
!---------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    input_field(i,kz,nv) = v(i,kz)
    source(i,kz,nv) = 0._wp
    lin_term(i,kz,nv) = 0._wp
    ! Diffusion coefficient for mean velocity is computed below (using updated TKE)
  END DO
END DO

DO i = i_start, i_end
  ! Dirichlet b.c. at the surface for mean wind as in operational ICON
  lower(i,nv) = 0._wp
!_nu  ! Neumann b.c. at the surface
!_nu  lower(i,nv) = -vmfl_s(i)/rho_hl(i,ke+1)
  ! Dirichlet upper b.c. using 'v' at 'kz=k_st-1' where 'v' is not modified by turbulence
  upper(i,nv) = v(i,k_st-1)
END DO

!---------------------------------------------------------------------------------------------------
! Determine surface-layer transfer velocity on the basis of input surface momentum flux
!---------------------------------------------------------------------------------------------------

IF(l_tvm_sfcflx) THEN
  DO i = i_start, i_end
    ! Save input values of 'tvm' for eventual further use (array 'th_v_kz' is used as a storage)
    th_v_kz(i) = tvm(i)
    ! Magnitude of mean velocity difference between the surface and the first level above the surface
    str_01 = SQRT((u(i,ke)-lower(i,nu))**2+(v(i,ke)-lower(i,nv))**2)
    ! Magnitude of kinematic surface momentum flux
    str_02 = SQRT(umfl_s(i)*umfl_s(i)+vmfl_s(i)*vmfl_s(i))/rho_hl(i,ke+1)
    ! Surface-layer transfer velocity
    tvm(i) = str_02/MAX(str_01, small)
    ! Limit surface-layer transfer velocity
    tvm(i) = MIN(tvm(i), flim_tvm_sfcflx*str_01)
  END DO
END IF

!---------------------------------------------------------------------------------------------------
! Solution of tridiagonal equation systems
!---------------------------------------------------------------------------------------------------

! The non-stationary flag 'fnonsta' must be set equal to 1, if a non-stationary equation is solved.
! If a steady-state solution is to be found (the time-rate-of-change term is dropped out),
! 'fnonsta' must be set equal to 0, 'input_field' must be zero as well,
! and an arbirtrary time step 'dt' can be used (e.g., 'dt=1').

! Note that within 'tridiag' the tridiagonal systems is actually solved
! for the levels 'k_st+1' through 'ke'.
! In order to solve for the levels 'k_st' through 'ke', routines
! 'coef_tridiag' and 'tridiag' should be called with 'k_st=k_st-1'.
! Make sure that all required fields are defined at the level 'kz=k_st-1'.
! For specific cloud water content, 'k_st' is actually 'k_st_cld'.

! TKE
! Set coefficients of the tridiagonal equation system
CALL coef_tridiag(ie=ie, ke=ke, k_st=k_st-1, i_start=i_start, i_end=i_end,  &
 &                dt=dt, fnonsta=1._wp,                                     &
 &                hhl=hhl(:,:), coef=diff_tke(:,:),                         &
 &                field=input_field(:,:,ntke),                              &
 &                source=source(:,:,ntke), lin_term=lin_term(:,:,ntke),     &
 &                rho_fl=rho(:,:), rho_hl=rho_hl(:,:),                      &
 &                low_bc_type='Dirichlet', upp_bc_type='Dirichlet',         &
 &                low_bc=lower(:,ntke), upp_bc=upper(:,ntke),               &
 &                grid=1, impl=impl_tke,                                    &
 &                a=a(:,:), b=b(:,:), c=c(:,:), f=f(:,:))
! Solve tridiagonal equation system
CALL tridiag(ie, ke, k_st-1, i_start, i_end, a(:,:), b(:,:), c(:,:), f(:,:), output_field(:,:,ntke))

! Update TKE, compute diffusion coefficients for mean fields using updated TKE.
! Note that diffusion coefficients for mean fields are limited by 'val1' and 'val2',
! which is at variance with diffusion coefficients for second-order (and third-order) moments.
DO kz = k_st, ke
  DO i = i_start, i_end
    ! At this point, TKE is limited from below by 'small' rather than by 'tkemin_ts'
    tke_new(i,kz) = MAX(output_field(i,kz,ntke), small)
    tau_e(i,kz) = length(i,kz)*SQRT(tke_new(i,kz))/c_eps_var(i,kz)
    ! Diffusion coefficient for mean velocity
    tkvm(i,kz) = MAX(val1(i,kz), tau_e(i,kz)*stab_mom(i,kz))
    ! Diffusion coefficient for mean scalar quantities
    diff_sclr(i,kz) = MAX(val2(i,kz), tau_e(i,kz)*stab_sclr(i,kz))
  END DO
END DO

! Scalar (co)variances
IF(l_tkesv) THEN
  ! TKESV scheme: scalar (co)variances are determined from prognostic transport equations
  DO n = ntt, nqq
    CALL coef_tridiag(ie=ie, ke=ke, k_st=k_st-1, i_start=i_start, i_end=i_end,  &
     &                dt=dt, fnonsta=1._wp,                                     &
     &                hhl=hhl(:,:), coef=diff_sv(:,:),                          &
     &                field=input_field(:,:,n),                                 &
     &                source=source(:,:,n), lin_term=lin_term(:,:,n),           &
     &                rho_fl=rho(:,:), rho_hl=rho_hl(:,:),                      &
     &                low_bc_type='Neumann', upp_bc_type='Dirichlet',           &
     &                low_bc=lower(:,n), upp_bc=upper(:,n),                     &
     &                grid=1, impl=impl_sv,                                     &
     &                a=a(:,:), b=b(:,:), c=c(:,:), f=f(:,:))
    CALL tridiag(ie, ke, k_st-1, i_start, i_end, a(:,:), b(:,:), c(:,:), f(:,:), output_field(:,:,n))
  END DO
ELSE
  ! One-equation TKE scheme: scalar (co)variances are determined from diagnotic algebraic equations
  DO n = ntt, nqq
    DO kz = k_st, ke
      DO i = i_start, i_end
        output_field(i,kz,n) = -source(i,kz,n)/lin_term(i,kz,n)
      END DO
    END DO
  END DO
END IF

! Mean scalar quantities
! If transport equation for the total water specific humidity is used, 'nqv' points to 'q_t'.
! If separate transport equations are used for 'qv'and 'qc',
! then 'nqv' points to 'qv', and 'qc' should be treated separately.
! Type of surface boundary conditions for mean scalar quantities (must be Neumann at present)
low_bc_type_meanscl = 'Neumann'
IF(low_bc_type_meanscl == 'Dirichlet') THEN
  WRITE(nameerr,*) "TKESV, turb_tkesv"
  WRITE(texterr,*) "Neumann surface boundary conditions must be used for mean scalar quantities"
  CALL finish(TRIM(nameerr), TRIM(texterr))
END IF
DO n = nt, nqv
  CALL coef_tridiag(ie=ie, ke=ke, k_st=k_st-1, i_start=i_start, i_end=i_end,         &
   &                dt=dt, fnonsta=1._wp,                                            &
   &                hhl=hhl(:,:), coef=diff_sclr(:,:),                               &
   &                field=input_field(:,:,n),                                        &
   &                source=source(:,:,n), lin_term=lin_term(:,:,n),                  &
   &                rho_fl=rho(:,:), rho_hl=rho_hl(:,:),                             &
!_nu   &                low_bc_type=TRIM(low_bc_type_meanscl), upp_bc_type='Neumann',    &
   &                low_bc_type=TRIM(low_bc_type_meanscl), upp_bc_type='Dirichlet',  &
   &                low_bc=lower(:,n), upp_bc=upper(:,n),                            &
   &                grid=2, impl=impl_meansclr,                                      &
   &                a=a(:,:), b=b(:,:), c=c(:,:), f=f(:,:))
  CALL tridiag(ie, ke, k_st-1, i_start, i_end, a(:,:), b(:,:), c(:,:), f(:,:), output_field(:,:,n))
END DO

! Prognostic equation for 'qc' is only used if computations are performed in terms of
! non-conservative variables 'qv' and 'qc'
IF(.NOT.l_qtprog) THEN
  ! Clouds are considered up to the level 'k_st_cld'
  CALL coef_tridiag(ie=ie, ke=ke, k_st=k_st_cld-1, i_start=i_start, i_end=i_end,  &
   &                dt=dt, fnonsta=1._wp,                                         &
   &                hhl=hhl(:,:), coef=diff_sclr(:,:),                            &
   &                field=input_field(:,:,nqc),                                   &
   &                source=source(:,:,nqc), lin_term=lin_term(:,:,nqc),           &
   &                rho_fl=rho(:,:), rho_hl=rho_hl(:,:),                          &
!_nu   &                low_bc_type='Neumann', upp_bc_type='Neumann',                 &
   &                low_bc_type='Neumann', upp_bc_type='Dirichlet',               &
   &                low_bc=lower(:,nqc), upp_bc=upper(:,nqc),                     &
   &                grid=2, impl=impl_meansclr,                                   &
   &                a=a(:,:), b=b(:,:), c=c(:,:), f=f(:,:))
  CALL tridiag(ie, ke, k_st_cld-1, i_start, i_end, a(:,:), b(:,:), c(:,:), f(:,:), output_field(:,:,nqc))
END IF

! Mean velocity
DO n = nu, nv
  CALL coef_tridiag(ie=ie, ke=ke, k_st=k_st-1, i_start=i_start, i_end=i_end,  &
   &                dt=dt, fnonsta=1._wp,                                     &
   &                hhl=hhl(:,:), coef=tkvm(:,:),                             &
   &                field=input_field(:,:,n),                                 &
   &                source=source(:,:,n), lin_term=lin_term(:,:,n),           &
   &                rho_fl=rho(:,:), rho_hl=rho_hl(:,:),                      &
! Dirichlet b.c. at the surface for mean wind as in operational ICON
   &                low_bc_type='Dirichlet', upp_bc_type='Dirichlet',         &
!_nu    &                low_bc_type='Neumann', upp_bc_type='Dirichlet',           &
   &                low_bc=lower(:,n), upp_bc=upper(:,n),                     &
   &                grid=2, impl=impl_meanwind,                               &
   &                a=a(:,:), b=b(:,:), c=c(:,:), f=f(:,:), tvm=tvm(:))
  CALL tridiag(ie, ke, k_st-1, i_start, i_end,a(:,:), b(:,:), c(:,:), f(:,:), output_field(:,:,n))
END DO

!---------------------------------------------------------------------------------------------------
! Restore input values of 'tvm' for eventual further use
!---------------------------------------------------------------------------------------------------

IF(l_tvm_sfcflx) THEN
  DO i = i_start, i_end
    tvm(i) = th_v_kz(i)
  END DO
END IF

!---------------------------------------------------------------------------------------------------
! Update and clip TKE and scalar (co)variances
!---------------------------------------------------------------------------------------------------

! All levels apart from the surface (TKE is updated above)
DO kz = k_st, ke
  DO i = i_start, i_end
    qt_new (i,kz) = output_field(i,kz,nqt)
    ! Scalar variances are non-negative, 'tt' is limited from above
    tt_new (i,kz) = MIN(MAX(output_field(i,kz,ntt),small),ttvarmax_ts)
    qq_new (i,kz) = MAX(output_field(i,kz,nqq),small)
  END DO
END DO

! Surface values of TKE and scalar (co)variances
DO i = i_start, i_end
  ! Dirichlet surface b.c. is used, where
  ! TKE at 'ke+1' is set proportional to the surface friction velocity
  ! or to the TKE determined within the surface-layer scheme.
  ! The surface value of the TKE ('ke+1') should not be updated within the present routine.
  ! However, if the TKESV scheme is used off-line and the surace TKE is not computed within
  ! a surface-layer scheme, it should be updated here. To this end, use
  ! tke_new(i,ke+1) = MAX(lower(i,ntke), small) and
  ! tke_tens(i,ke+1) = tke_new(i,ke+1) - tke(i,ke+1).
  tke_new(i,ke+1) = tke(i,ke+1)
  tke_tens(i,ke+1) = 0._wp
  ! Neumann lower b.c. for scalar (co)variances,
  ! set (co)variance values at 'ke+1' equal to their values at 'ke'
  tt_new(i,ke+1) = tt_new(i,ke)
  qt_new(i,ke+1) = qt_new(i,ke)
  qq_new(i,ke+1) = qq_new(i,ke)
END DO
! N.B.
! Although Robin b.c. are actually applied at the surface when solving transport equations
! for scalar (co)variances, the (co)variance values at the surface ('ke+1') are set equal
! to their values at the fist model level above the surface ('ke').
! This corresponds to the Neumann surface b.c. with the zero
! surface fluxes (zero gradients) of the scalar (co)variances.
! The following arguments can be adduced in favour of this choice.
! (i) No similarity theory has been developed so far for the atmosheric surface layer over thermally
! heterogeneous surfaces. Hence, there is no physically sound formulation of the vertical profiles
! of the second-order moments in the surface layer that is required to diagnose the surface values.
! A straightforward application of a finate-difference analogue of the Robin b.c. formulation
! results in spurious surface values of the scalar (co)variances.
! (ii) Setting scalar (co)variances at the surface equal to their values at the fist model level
! above the surface is actually commensurate with the Monin-Obukhov similarity theory (MOST).
! Within the framework of MOST, second-order moments are depth constant within the surface layer.
! This is incompatible with the Robin b.c. For lack of a better recipe, however, this
! approach can be taken (at least as a first approximation).

!---------------------------------------------------------------------------------------------------
! Temperature increment due to the TKE dissipation heating
!---------------------------------------------------------------------------------------------------

! Dissipation heatig rate is at full levels
IF(ltmpcor) THEN
  DO kz = k_st, ke-1
    DO i = i_start, i_end
      ! Use 't_tens' as a temporary storage
      t_tens(i,kz) = (tke_new(i,kz)+tke_new(i,kz+1))*dt/((tau_diss(i,kz)+tau_diss(i,kz+1))*cpd)
    END DO
  END DO
  ! Level 'ke' is treated separately; 'tau_diss' at half level 'ke' is used
  ! to avoid spurious too large temperature increments near the surface
  ! where the TKE dissipation time scale tends to zero.
  ! Note that at this point TKE is limited from below by 'small' rather than by 'tkemin_ts'.
  DO i = i_start, i_end
    t_tens(i,ke) = 0.5_wp*(tke_new(i,ke)+tke_new(i,ke+1))*dt/(tau_diss(i,ke)*cpd)
  END DO
END IF

!---------------------------------------------------------------------------------------------------
! Clipping and final update
!---------------------------------------------------------------------------------------------------

! Update values of prognostic variables ('qc' is treated separately)
DO kz = k_st, ke
  DO i = i_start, i_end
    ! TKE is limited from below and above
    tke_new(i,kz) = MIN(MAX(tke_new(i,kz),tkemin_ts),tkemax_ts)
    ! Here, 't_new' is the liquid water potential temperature
    t_new  (i,kz) = output_field(i,kz,nt)
    ! Specific humidity or specific total water content
    qv_new (i,kz) = MAX(output_field(i,kz,nqv),0._wp)
    ! Horizontal velocity components
    u_new  (i,kz) = output_field(i,kz,nu)
    v_new  (i,kz) = output_field(i,kz,nv)
  END DO
END DO

! Determine specific cloud water content through the grid-scale saturation adjustment
! using linearized saturation specific humidity curve
DO kz = k_st_cld, ke
  DO i = i_start, i_end
    ! Total water specific humidity (computed differently as dependent on 'l_qtprog')
    q_t(i,kz) = MERGE(qv_new(i,kz), qv_new(i,kz)+MAX(output_field(i,kz,nqc),0._wp), (l_qtprog))
    ! Pressure from Exner pressure
    str_01 = p0ref*EXP(cpd_o_rd*LOG(MAX(epr(i,kz),small)))
    ! Liquid water absolute temperature ('t_new' is the liquid water potential temperature)
    str_02 = t_new(i,kz)*epr(i,kz)
    ! Saturation specific humidity at 't_l'
    q_s = spec_humi(sat_pres_water(str_02), str_01)
    ! Derivative "d qs(T_l)/d T"
    dqsdt_at_tl = dqsatdT(q_s, str_02)
    ! Thermodynamic factor
    str_03 = 1._wp+alvdcp*dqsdt_at_tl
    ! Linearized saturation excess/deficit (s-variable)
    str_04 = (q_t(i,kz)-q_s)/str_03
    ! Specific cloud water content
    qc_new(i,kz) = MIN(MAX(str_04, 0._wp), q_t(i,kz))
    ! Specific humidity
    qv_new(i,kz) = q_t(i,kz) - qc_new(i,kz)
    ! Tendency of specific cloud water content
    qc_tens (i,kz) = ( qc_new(i,kz) -  qc(i,kz) )/dt
  END DO
END DO

! 'qc_new' is unchanged and 'qc_tens' is set to zero above the level 'k_st_cld'
DO kz = 1, k_st_cld-1
  DO i = i_start, i_end
    qc_new(i,kz) = qc(i,kz)
    qc_tens(i,kz) = 0._wp
  END DO
END DO

! Update ICON prognostic variables (note that the absolute temperature is output),
! compute tendencies of mean quantities and of the TKE,
! set eddy diffusion coefficient for scalars 'tkvh' for the output,
! compute optional quantities
DO kz = k_st, ke
  DO i = i_start, i_end
    ! Liquid water potential temperature
    th_l(i,kz) = t_new(i,kz)
    ! Here, 't_new' is the absolute temperature
    t_new(i,kz) = t_new(i,kz)*epr(i,kz) + alvdcp*qc_new(i,kz)
    ! Add temperature increment due to TKE dissipation heating
    IF(ltmpcor) THEN
      t_new(i,kz) = t_new(i,kz) + t_tens(i,kz)
    END IF
    ! Tendencies of mean quantities, 't_tens' is the tendency of absolue temperature
    ! ('qc_tens' is computed above)
    t_tens  (i,kz) = (  t_new(i,kz) -   t(i,kz) )/dt
    qv_tens (i,kz) = ( qv_new(i,kz) -  qv(i,kz) )/dt
    u_tens  (i,kz) = (  u_new(i,kz) -   u(i,kz) )/dt
    v_tens  (i,kz) = (  v_new(i,kz) -   v(i,kz) )/dt
    ! TKE tendency
    tke_tens(i,kz) = (tke_new(i,kz) - tke(i,kz) )/dt
    ! 'tkvh' for the output
    ! Note that 'diff_sclr' used within the framework of the TKESV scheme is not a good estimate of 'tkvh'
    ! if 'tkvh' is to be used within the framework of a down-grdient diffusion approximation.
    ! Setting 'tkvh' equal to 'tkvm' for the output may be a better option.
    tkvh(i,kz) = diff_sclr(i,kz)
    ! Eddy dissipation rate
    IF(PRESENT(edr)) THEN
      ! 'edr' is at half levels
      edr(i,kz) = tke_new(i,kz)/tau_diss(i,kz)
    END IF
    ! Diagnostic quantities (fluxes) for the output
    IF (PRESENT(tet_flux).AND.PRESENT(vap_flux).AND.PRESENT(liq_flux)) THEN
      vap_flux(i,kz) = - u_w(i,kz)*grad_u(i,kz) - v_w(i,kz)*grad_v(i,kz)
      tet_flux(i,kz) = - beta(i,kz)*w_th_v(i,kz)
      tet_flux(i,kz) = MAX(tet_flux(i,kz),vap_flux(i,kz)*(1.0_wp/(1.0_wp+(d_m-d_4)/d_5)-1.))
      liq_flux(i,kz) = (diff_tke(i,kz)*(tke_new(i,MAX(kz-1,k_st))-tke_new(i,kz))*rdz_full(i,MAX(kz-1,k_st)) &
       &             -  diff_tke(i,MIN(kz+1,ke))*(tke_new(i,kz)-tke_new(i,MIN(kz+1,ke)))*rdz_full(i,MIN(kz,ke)))*rdz_half(i,kz)
    END IF
  END DO
END DO

! Mean quantities, TKE, scalar (co)variances, eddy diffusion coefficients, 'edr',
! and tendencies above the level 'k_st'
DO kz = 1, k_st-1
  DO i = i_start, i_end
    ! Mean quantities are not modified ('qc' is computed above)
     t_new(i,kz)  = t(i,kz)
     qv_new(i,kz) = qv(i,kz)
     u_new(i,kz)  = u(i,kz)
     v_new(i,kz)  = v(i,kz)
    ! Tendencies of mean quantities are zero ('qc_tens' is computed above)
    t_tens (i,kz) = 0._wp
    qv_tens(i,kz) = 0._wp
    u_tens (i,kz) = 0._wp
    v_tens (i,kz) = 0._wp
    ! TKE and scalar (co)variances are equal to their values at the level 'k_st'
    tke_new(i,kz) = tke_new(i,k_st)
    tt_new(i,kz) = tt_new(i,k_st)
    qt_new(i,kz) = qt_new(i,k_st)
    qq_new(i,kz) = qq_new(i,k_st)
    ! TKE tendency
    tke_tens(i,kz) = (tke_new(i,kz) - tke(i,kz) )/dt
    ! Diffusion coefficients are equal to their valuas at 'k_st+1'
    tkvm(i,kz) = tkvm(i,k_st)
    tkvh(i,kz) = tkvh(i,k_st)
    ! 'edr' is optional
    IF(PRESENT(edr)) THEN
      edr(i,kz) = edr(i,k_st)
    END IF
    ! Optional diagnostic quantities
    IF (PRESENT(tet_flux).AND.PRESENT(vap_flux).AND.PRESENT(liq_flux)) THEN
      tet_flux(i,kz) = tet_flux(i,k_st)
      vap_flux(i,kz) = vap_flux(i,k_st)
      liq_flux(i,kz) = liq_flux(i,k_st)
    END IF
  END DO
END DO

! Smooth TKE and scalar (co)variances in time, recompute TKE tendency
IF(l_timesmth_var) THEN
  str_01 = 1._wp - ftimesmth_var
  DO kz = 1, ke+1
    DO i = i_start, i_end
      tke_new(i,kz) = ftimesmth_var*tke_new(i,kz) + str_01*tke(i,kz)
      qt_new (i,kz) = ftimesmth_var*qt_new (i,kz) + str_01*qt (i,kz)
      tt_new (i,kz) = ftimesmth_var*tt_new (i,kz) + str_01*tt (i,kz)
      qq_new (i,kz) = ftimesmth_var*qq_new (i,kz) + str_01*qq (i,kz)
      tke_tens(i,kz) = (tke_new(i,kz) - tke(i,kz) )/dt
    END DO
  END DO
END IF

!---------------------------------------------------------------------------------------------------
! End calculations
!===================================================================================================

END SUBROUTINE turb_tkesv

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Prognostic variables of the TKESV scheme are initialized.
!!
!! The TKE and the scalar (co)variances are computed from the truncated transport equations,
!! where the third-order transport terms and the time-rate-of-change terms are neglected.
!! That is, an equilibrium production-dissipation balance is assumed.
!! A 0/1 approach is used to account for the effect of clouds on the TKE and scalar (co)variances.
!! The amount of cloud condensate that comes from the host model is utilized.
!! In ICON, it is computed with the aid of the grid-scale saturation adjustment procedure
!! that does not account for the sub-grid scale variability of temperature and humidity.
!!
!! In the future, a more advanced initialization procedure may be used.
!! Fractional cloudieness should be accounted for, and
!! the TKE and scalar (co)variances should be computed on the basis of their transport equations,
!! where the time-rate-of-change terms are neglected
!! but the third-order transport terms are retained.
!!

SUBROUTINE init_turb_tkesv(ie, ke, i_start, i_end, gz0, hhl, rdz_half, epr, u, v, t, qv, qc,  &
 &                         tke, tt, qt, qq, rcld, tkvm, tkvh)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

! Procedure arguments

! "(fl)" and "(hl)" indicate full levels and half levels, respectively.

! Input arguments

INTEGER, INTENT(IN) :: &
 &  ie               , & !< number of grid points in the horizontal direction
 &  ke               , & !< index of the lowest full model level
 &  i_start          , & !< start index of horizontal loop
 &  i_end                !< end index of horizontal loop

REAL (KIND=wp), DIMENSION(:), INTENT(IN) :: &
 &  gz0         !< roughness length * g [ m^{2} s^{-2} ]

REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  hhl               !< height of model half levels       [ m ]
REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  rdz_half          !< inverse depth of half layers      [ m^{-1} ]
                      !< (inverse distance between adjacent full levels)

REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  epr          !< Exner pressure (fl)               [ - ]

REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  u        , & !< zonal wind component (fl)         [ m s^{-1} ]
 &  v        , & !< meridional wind component (fl)    [ m s^{-1} ]
 &  t        , & !< absolute temperature (fl)         [ K ]
 &  qv       , & !< specific humidity (fl)            [ Kg Kg^{-1} ]
 &  qc           !< specific cloud water content (fl) [ Kg Kg^{-1} ]

! Output arguments
! (note that TKE has 'INTENT(INOUT)' since 'tke(i,ke+1)' is not handled
! by the TKESV initialization routines)

REAL(KIND=wp), DIMENSION(:,:), INTENT(INOUT) :: &
 &  tke          !< TKE (hl)                              [ m^{2} s^{-2} ]

REAL(KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 &  tt       , & !< temperature variance (hl)             [ K^{2} ]
 &  qq       , & !< humidity variance (hl)                [ (Kg Kg^{-1})^{2} ]
 &  qt           !< temperature-humidity covariance (hl ) [ K (Kg Kg^{-1}) ]

! Output optional arguments

REAL (KIND=wp), DIMENSION(:,:), OPTIONAL, INTENT(OUT) :: &
 &  rcld         !< standard deviation of linearized      [ Kg Kg^{-1} ]
                 !< saturation deficit/excess (s-variable) (hl)

REAL (KIND=wp), DIMENSION(:,:), OPTIONAL, INTENT(OUT) :: &
 &  tkvm      , & !< diffusion coefficient for mean velocity (hl)  [ m^{2} s^{-1} ]
 &  tkvh          !< diffusion coefficient for mean scalars (hl)   [ m^{2} s^{-1} ]

!===================================================================================================

! Local paramaters

! Indices, etc.
! The order of indices of prognostic variables matters;
! if the order is changed, the respective DO loops over variables should be modified accordingly
INTEGER, PARAMETER :: &
 &  numvar = 4      , & !< number of prognostic variables handled during the initialization
 &  ntt = 2         , & !< index of temperature variance
 &  nqt = 3         , & !< index of temperature-humidity covariance
 &  nqq = 4             !< index of humidity variance

! Security parameters
REAL(KIND=wp), PARAMETER :: &
 &  tkemax_ini = 1.0E+02_wp   , & !< Maximum value of TKE at the initialization [ m^{2} s^{-2} ]
 &  ttvarmax_ini = 1.0E+02_wp , & !< Maximum value of temperature variance at the initialization [ K^{2} ]
 &  taumax_ini = 1.0E+03_wp   , & !< Maximum value of turbulence time scale at the initialization [ s ]
 &  Rimax_ini  = 0.95_wp      , & !< Maximum value of Ri at the initialization [ - ]
 &  Rimin_ini  = -1.0E+02_wp  , & !< Minimum value of Ri at the initialization [ - ]
 &  Gm2lrg_ini = 1.0E+10_wp       !< Large value of Gm2 parameter (used for clipping) [ - ]

! Logical switches
LOGICAL, PARAMETER :: &
 &  l_dbg = .FALSE.            , & !< Logical switch for debugging
 &  l_smooth_ini = .TRUE.          !< .TRUE. means that profiles of the TKE and scalar (co)variances
                                   !< are smoothed

!===================================================================================================

! Local variables

! Variables used to call model abort if errors are encountered
CHARACTER(len=256) :: &
 &  nameerr         , &  !< name of procedure where an error occurs
 &  texterr              !< error/warning message text

! Variables used for debugging
INTEGER :: &
 &  kz_max_tke , &   !<
 &  kz_max_tt  , &   !<
 &  kz_max_qq  , &   !<
 &  kz_max_qt        !<
REAL(KIND=wp) :: &
 &  tke_max    , & !<
 &  tt_max     , & !<
 &  qq_max     , & !<
 &  qt_maxmin  , & !<
 &  ri_max     , & !<
 &  n2_max         !<

INTEGER :: &
 &  kz         , & !< loop index (vertical)
 &  i              !< loop index (horizontal)

! Storage variables
INTEGER ::       &
 &  istr_1         !<
REAL(KIND=wp) :: &
 &  str_01     , & !<
 &  str_02     , & !<
 &  str_03     , & !<
 &  str_04         !<

! Derived parameters/variables used to compute stability functions
REAL(KIND=wp) :: &
 &  Gh2        , & !< derived constant in the expressions of stability functions [ - ]
 &  a1         , & !<
 &  b1         , & !<
 &  b4         , & !<
 &  k1         , & !<
 &  k2         , & !<
 &  l1         , & !<
 &  l2         , & !<
 &  m2             !<

! Variables used to compute fractional cloud cover, buoyancy flux, and related quantities
REAL(KIND=wp) :: &
 &  q_s          , & !< saturated specific humidity [ - ]
 &  dqsdt_at_tl  , & !< d q_s /d T [ K^{-1} ]
 &  A_th         , & !< thermodynamic factor [ K ]
 &  f_ng         , & !< factor in non-Gaussian correction in the formulations of
                     !< of the buoyancy terms in the (co)variance equations [ - ]
 &  cld_intrp        !< cloud fraction intrpolated from full levels to half levels [ - ]

! Vertical grid related quantities
REAL (KIND=wp), DIMENSION(ie,ke) :: &
!_nu &  rdz_half   , & !< reciprocal of the vertical increment of half levels [ m^{-1} ]
 &  hwght          !< weights used to interpolate full-level quantities to half levels [ - ]

! Scalar fields (full levels)
REAL(KIND=wp), DIMENSION(ie,ke) :: &
 &  q_t        , & !< total water specific humidity [ - ] ([ Kg Kg^{-1} ])
 &  th         , & !< potential temperature [ K ]
 &  t_l        , & !< liquid water absolute temperature [ K ]
 &  th_l       , & !< liquid water potential temperature [ K ]
 &  temp_sgs   , & !< absolute temperature with due regard for fractional cloudiness [ K ]
 &  th_sgs     , & !< potential temperature with due regard for fractional cloudiness [ K ]
 &  q_l_sgs    , & !< specific cloud water content [ - ] ([ Kg Kg^{-1} ])
                   !< (computed with due regard for SGS variability of temperature and humidity)
 &  cld            !< (fractional) cloud cover [ - ]

! Vertical gradients and related quantities (half levels)
! (note that surface values are not required)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  grad_th_l , & !< vertical gradient of liquid water potential temperature [ K m^{-1} ]
 &  grad_q_t  , & !< vertical gradient of total water specific humidity [ m^{-1} ]
 &  grad_u    , & !< vertical gradient of u-component of velocity [ s^{-1} ]
 &  grad_v    , & !< vertical gradient of v-component of velocity [ s^{-1} ]
 &  S2            !< square of mean velocity shear [ s^{-2} ]

! Various quantities in the second-moment equatios (half levels)
! (note thats urface values are not required)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  beta      , & !< buoyancy parameter [ m s^{-2} K^{-1} ]
 &  P_th      , & !< thermodynamic factor [ K^{-1} ]
 &  Q_th      , & !< thermodynamic factor [ - ]
 &  bvf       , & !< Brent-Vaisala frequency squared [ s^{-2} ]
 &  dry_part  , & !< interpolation coefficients for partially cloudy atmosphere [ - ]
 &  wet_part  , & !< interpolation coefficients for partially cloudy atmosphere [ K ]
 &  r_tau     , & !< dissipation time scale ratio [ - ]
 &  c_eps_var     !< "Constant" in the dissipation term in the TKE equation
                  !< (different values for stably and unstably stratified layers are used,
                  !< or, alternatively, an interpolation between the two limiting values)

! Vertical fluxes of mean quantities (half levels)
! (note that surface values are not required)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  w_th_l    , & !< vertical flux of liquid water potential temperature [ K m s^{-1} ]
 &  w_q_t         !< vertical flux of total water content [ m s^{-1} ]

! Length and time scale, stability functions, diffusion coefficients, and related quantities (half levels)
! (note that surface values are not required)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  length              , & !< turbulence lengths scale [ m ]
 &  tau                 , & !< return-to-isotropy time scale [ s ]
 &  tau_diss            , & !< TKE dissipation time scale [ s ]
 &  Ri                  , & !< gradient Richardson number [ - ]
 &  Gm2                 , & !< derived quantity used to compute stability functions
 &  S2tau2              , & !< square of mean velocity shear times square of return-to-isotropy time scale [ - ]
 &  N2tau2              , & !< square of Brent-Vaisala frequency times square of return-to-isotropy time scale [ - ]
 &  tau_e               , & !< product of turbulence time scale and TKE [ m^{2} s^{-1} ]
                            !< (to within a constant, this is a diffusion coefficient)
 &  stab_sclr           , & !< stability function for scalars [ - ]
 &  diff_sclr               !< diffusion coefficient for mean scalar quantities [ m^{2} s^{-1} ]
 ! Diffusion coefficient for mean velocity is not required at the initialization.
 ! It may be needed in the future (e.g., if one-equation scheme is used).

! Arrays used to initialize second-order quantities (half levels);
! similar arrays are used to solve tridiagonal linear equation systems
! (note that surface values are not required)
REAL (KIND=wp), DIMENSION(ie,ke+1,numvar) :: &
 &  source                               , & !< source term for the variable being considered [ ]
 &  lin_term                                 !< respective coefficient of linear term [ ]

!---------------------------------------------------------------------------------------------------
! End of header
!---------------------------------------------------------------------------------------------------

!===================================================================================================
! Start calculations
!---------------------------------------------------------------------------------------------------

! Note that the total water specific humidity 'q_t', liquid water potential temperature 'th_l',
! and other thermodynamic variables are based on the quantities that come from the host model.
! In ICON, those quantities are computed with the aid of the grid-scale saturation
! adjustment procedure that does not account for the SGS variability of temperature and humidity.
! Hence, the specific cloud water content 'qc' is zero (no clouds)
! if the air is undersaturated with respect to the grid-box mean quantities.
! 'qc' from the host model must be zero above the level 'kstart_moist'.
! The buoyancy parameter 'beta' is computed with the potential temperature 'th', and
! the dissipation time scale ratio 'r_tau' is taken to be constant.

!---------------------------------------------------------------------------------------------------
! Consistency check, terminate model integration if errors are encountered
!---------------------------------------------------------------------------------------------------

! Index of vertical level above which turbulent mixing is ignored
IF(k_st < 2) THEN
  WRITE(nameerr,*) "TKESV, init_turb_tkesv"
  WRITE(texterr,*) "k_st < 2 but it should be 2 or greater"
  CALL finish(TRIM(nameerr), TRIM(texterr))
END IF

!---------------------------------------------------------------------------------------------------
! Compute several quantities handled by the TKESV scheme
!---------------------------------------------------------------------------------------------------

! The primary vertical grid, i.e., the height of model half levels 'hhl',
! is passed to the TKESV scheme as an input field.
! The full levels are half-way between the half levels.
! In the TKESV scheme is used outside ICON, the quantities related to the primary grid
! must be specified by a user as examplified below.
! In the TKESV scheme is used within ICON, pre-computed ICON fields are used.

! Vertical grid related quantities
! ('hwght' at 'kz=1' is undefined, it is not needed)
DO kz = 2, ke
  DO i = i_start, i_end
    str_01 = hhl(i,kz-1)-hhl(i,kz+1)
    ! 'rdz_half' is used to compute vertical gradients of full-level quantities
    ! rdz_half(i,kz) = 2._wp/str_01
    ! 'hwght' is used to interpolate quantities defined at full levels to half levels
    hwght(i,kz) = (hhl(i,kz)-hhl(i,kz+1))/str_01
  END DO
END DO

! Thermodynamic quantities at full levels, except for 'r_tau' and 'beta' that are at half levels
! (note that the loop starting index is 1)
DO kz = 1, ke
  DO i = i_start, i_end
    ! Total water specific humidity
    q_t(i,kz) = qv(i,kz)+qc(i,kz)
    ! Potential temperature
    th(i,kz) = t(i,kz)/epr(i,kz)
    ! Liquid water absolute temperature
    t_l(i,kz) = t(i,kz)-alvdcp*qc(i,kz)
    ! Liquid water potential temperature
    th_l(i,kz) = t_l(i,kz)/epr(i,kz)
    ! Dissipation time scale ratio
    r_tau(i,kz) = crtau_ts
    ! Buoyancy parameter (note the sign) is computed with 'th' interpolated to half levels
    ! 'istr_1' is used to avoid "array reference out of bounds (0 < 1)".
    istr_1 = MAX(kz-1,1)
    str_01 = MERGE(th(i,kz)+(th(i,istr_1)-th(i,kz))*hwght(i,kz), th(i,kz), (kz > 1))
    beta(i,kz) = -grav/str_01
  END DO
END DO

! Vertical gradients of mean quantities and square of mean velocity shear at half levels
! Gradients at the surface ('ke+1') are not required
DO kz = k_st, ke
  DO i = i_start, i_end
    grad_u(i,kz) = (u(i,kz-1)-u(i,kz))*rdz_half(i,kz)
    grad_v(i,kz) = (v(i,kz-1)-v(i,kz))*rdz_half(i,kz)
    grad_th_l(i,kz) = (th_l(i,kz-1)-th_l(i,kz))*rdz_half(i,kz)
    grad_q_t(i,kz) = (q_t (i,kz-1)-q_t(i,kz))*rdz_half(i,kz)
    S2(i,kz) = grad_u(i,kz)*grad_u(i,kz)+grad_v(i,kz)*grad_v(i,kz)
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Saturation adjustment and clouds
!---------------------------------------------------------------------------------------------------

! For the initialization, specific cloud water content that comes from the host model is used.
! 'qc' is computed with the aid of the grid-scale saturation adjustment procedure that does not
! account for the SGS variability of temperature and humidity (a 1/0 cloud scheme).
! In the future, a more sophisticated cloud scheme may be utilized
! (curently, the '*_sgs' variables are actually placeholders).

! Quantities are at full levels
! (note that the loop starting index is 1)
DO kz = 1, ke
  DO i = i_start, i_end
    ! '*_sgs' quantities are the same as the respective quantities based on grid-scale 'qc'
    q_l_sgs(i,kz) = qc(i,kz)
    temp_sgs(i,kz) = t(i,kz)
    th_sgs(i,kz) = th(i,kz)
    ! Cloud fraction (0/1 approach)
    cld(i,kz) = MERGE(1._wp, 0._wp, (qc(i,kz) > small))
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Interpolation coefficients for partially cloudy atmosphere, Brent-Vaisala frequency
!---------------------------------------------------------------------------------------------------

! With 0/1 cloud scheme, 'f_ng' is equal to 1
f_ng = 1._wp

DO kz = k_st, ke
  DO i = i_start, i_end
    ! Exner pressure interpolated linearly between full levels
    str_01 = epr(i,kz)+(epr(i,kz-1)-epr(i,kz))*hwght(i,kz)
    ! Pressure from Exner pressure
    str_02 = p0ref*EXP(cpd_o_rd*LOG(MAX(str_01,small)))
    ! Liquid water absolute temperature interpolated linearly between full levels
    str_03 = t_l(i,kz)+(t_l(i,kz-1)-t_l(i,kz))*hwght(i,kz)
    ! N.B. Mixed phase can be considered using interpolation between 'sat_pres_water' and 'sat_pres_ice'
    ! Saturation specific humidity
    q_s = spec_humi(sat_pres_water(str_03),str_02)
    ! Derivative "d qs(T_l)/d T"
    dqsdt_at_tl = dqsatdT(q_s,str_03)
    ! Thermodynamic factors
    P_th(i,kz) = str_01*dqsdt_at_tl
    Q_th(i,kz) = 1._wp+alvdcp*dqsdt_at_tl
    ! Specific total water content at half levels
    str_01 = q_t(i,kz)+(q_t(i,kz-1)-q_t(i,kz))*hwght(i,kz)
    ! Potential temperature at half levels
    str_02 = th_sgs(i,kz)+(th_sgs(i,kz-1)-th_sgs(i,kz))*hwght(i,kz)
    ! Absolute temperature at half levels
    str_03 = temp_sgs(i,kz)+(temp_sgs(i,kz-1)-temp_sgs(i,kz))*hwght(i,kz)
    ! Specific cloud water content at half levels
    str_04 = q_l_sgs(i,kz)+(q_l_sgs(i,kz-1)-q_l_sgs(i,kz))*hwght(i,kz)
    ! Thermodynamic factor
    A_th = (str_02/str_03)*alvdcp*(1._wp+(Rvd-1._wp)*str_01-Rvd*str_04)-Rvd*str_02
    ! Cloud fraction interpolated linearly between full levels
    cld_intrp = cld(i,kz)+(cld(i,kz-1)-cld(i,kz))*hwght(i,kz)
    ! Interpolation coefficients between "dry" and "wet" limits
    str_03 = MIN(f_ng*cld_intrp, 1._wp)
    dry_part(i,kz) = 1._wp + (Rvd-1._wp)*str_01 - Rvd*str_04 - str_03*A_th*P_th(i,kz)/Q_th(i,kz)
    wet_part(i,kz) = (Rvd-1._wp)*str_02                    + str_03*A_th/Q_th(i,kz)
  END DO
END DO

! Brent-Vaisala frequency, "constant" in the dissipation term in the TKE equation (half levels)
DO kz = k_st, ke
  DO i = i_start, i_end
    ! Minus square of Brent-Vaisala frequency
    bvf(i,kz) = beta(i,kz)*(grad_th_l(i,kz)*dry_part(i,kz)+grad_q_t(i,kz)*wet_part(i,kz))
    ! Different values of 'c_eps_var' in stable and unstable stratification are used
    c_eps_var(i,kz) = MERGE(c_eps_ssl, c_eps, (-bvf(i,kz) > 0._wp))
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Turbulent length scale, gradient Richardson number
! The simplest Blackadar formulation of the lenght scale is used for the initialization
! (since the TKE is not yet determined, no formulation incorporating TKE can be used).
!---------------------------------------------------------------------------------------------------

! Quantities are at half levels
DO kz = k_st, ke
  DO i = i_start, i_end
    ! Ad hoc tuning of length scale (see comments in 'mo_data_tkesv')
    str_01 = akt*(hhl(i,kz)-hhl(i,ke+1)) + lz0flag*akt*gz0(i)/grav
    length(i,kz) = str_01*l_inf/(str_01+l_inf)
    Ri(i,kz) = -bvf(i,kz)/MAX(S2(i,kz),small)
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Derived constants used to compute equilibrium TKE (production-dissipation balance, level 2 scheme)
!---------------------------------------------------------------------------------------------------

a1 = 2._wp*H1*Ctt*Ctt
k1 = 2._wp*Ctt
k2 = 3._wp*Ctt*Ctt
Gh2 = (-7._wp*Fu-3._wp*Ft*Ctt-2._wp+SQRT((Fu+2._wp)**2+3._wp*Ft*Ctt*(2._wp*Fu+3._wp*Ft*Ctt+4._wp)))  &
 &  / (2._wp*Fu*(4._wp*Fu+3._wp*Ft*Ctt+2._wp))

!---------------------------------------------------------------------------------------------------
! Stability functions and diffusivities for momentum and for scalars,
! equilibrium TKE, vertical fluxes, equilibrium scalar variances
! (second-order moments are at half levels)
!---------------------------------------------------------------------------------------------------

IF(l_dbg) THEN
  kz_max_tke  = 1
  tke_max = 0._wp
  ri_max  = 0._wp
  n2_max  = 0._wp
END IF

! TKE
TKE_vertical_loop: DO kz = k_st, ke
  DO i = i_start, i_end

    ! Derived parameters used to compute equilibrium TKE
    b1 = -2._wp*H1*Ctt*Ctt*Ct1*Ct2+2._wp*cn2o3*Ctt*Fu*Ri(i,kz)*(2._wp*H1+C2-2*C1-1.5_wp*Ct1)
    b4 = 2._wp*H1*Ctt*Ctt*Ft*Ri(i,kz)
    l1 = 2._wp*(Fu*Ri(i,kz)+Ct2*H1*Ctt-C2*Ctt*(2._wp*C1+D))
    l2 = Ctt*(7._wp*Fu*Ri(i,kz)+3._wp*Ft*Ctt*Ri(i,kz)-3._wp*Ct1*Ct2*Ctt-3._wp*C2*Ctt*(2._wp*C1+D))
    m2 = 3._wp*Fu*Ft*Ctt*Ri(i,kz)*Ri(i,kz)+4._wp*Fu*Fu*Ri(i,kz)*Ri(i,kz)-2._wp*Ct2*Fu*ctt*Ri(i,kz)*(C2-2._wp*C1)  &
     &   -C2*Ctt*(2._wp*C1+D)*(3._wp*Ft*Ctt*Ri(i,kz)-3._wp*Ct1*Ct2*Ctt+4._wp*Fu*Ri(i,kz))
    Gm2(i,kz) = (a1-l2-k1*Ri(i,kz)-SQRT((l2+k1*Ri(i,kz)-a1)*(l2+k1*Ri(i,kz)-a1)  &
     &          -4._wp*k2*(m2+l1*Ri(i,kz)-b1-b4)))/(2._wp*(m2+l1*Ri(i,kz)-b1-b4))
    ! Set Gm2 to a large value at strongly stable stratification
    Gm2(i,kz) = MERGE(Gm2lrg_ini, Gm2(i,kz), (Ri(i,kz) > Rimax_ini))
    ! Equilibrium TKE (production dissipation balance, level 2 scheme)
    tke(i,kz) = length(i,kz)*length(i,kz)*S2(i,kz)/MAX(Gm2(i,kz)*c_eps_var(i,kz)*c_eps_var(i,kz),small)
    ! Equilibrium TKE in free convection regime (large negative Ri) (note that 'Gh2' is negative)
    tke(i,kz) = MERGE(length(i,kz)*length(i,kz)*(-bvf(i,kz))/(Gh2*c_eps_var(i,kz)*c_eps_var(i,kz)),  &
     &                tke(i,kz), (Ri(i,kz) < Rimin_ini))
    ! Clip TKE (limit from below)
    tke(i,kz) = MAX(tke(i,kz),tkemin_ts)

! Compute maximum TKE
IF(l_dbg) THEN
  IF(tke(i,kz) > tke_max) THEN
    kz_max_tke  = kz
    tke_max = tke(i,kz)
    ri_max  = Ri(i,kz)
    n2_max  = bvf(i,kz)
  END IF
END IF

  END DO
END DO TKE_vertical_loop

! Save maximum TKE and other values
IF(l_dbg) THEN
  WRITE(*,10) kz_max_tke, tke_max, ri_max, n2_max
  10 FORMAT('tkesv_init_START: kz_max_tke=', I3, '   TKE_max=', E12.5, '   Ri=', E12.5, '   N2=', E12.5)
END IF

! Fluxes and scalar (co)variances
DO kz = k_st, ke
  DO i = i_start, i_end

    ! Turbulence time scale and diffusion coefficients based on the equilibrium TKE (level 2 scheme)
    tau(i,kz) = length(i,kz)/(MAX(SQRT(tke(i,kz)),small)*c_eps_var(i,kz))
    ! Limit 'tau'
    tau(i,kz) = MERGE(tau_ri_ref, tau(i,kz), (tau(i,kz) < small))
    tau(i,kz) = MIN(tau(i,kz),taumax_ini)
    ! Dissipation time scales are proportional to the return-to-isotropy time scales
    tau_diss(i,kz) = tau(i,kz)
    ! Clipping 'tau' has no effect on 'tau_e'
    tau_e(i,kz) = length(i,kz)*SQRT(tke(i,kz))/c_eps_var(i,kz)

    ! Stability functions and diffusivities for scalars
    N2tau2(i,kz) = tau(i,kz)*tau(i,kz)*bvf(i,kz)
    S2tau2(i,kz) = tau(i,kz)*tau(i,kz)*S2(i,kz)
    stab_sclr(i,kz) = Pstab2_5(N2tau2(i,kz),S2tau2(i,kz))/Qstab2_5(N2tau2(i,kz),S2tau2(i,kz))
    diff_sclr(i,kz) = tau_e(i,kz)*stab_sclr(i,kz)
    ! Diffusion coefficient for mean velocity is not required in the current configuration
    ! of the TKESV scheme. It may be needed in the future, e.g., if one-equation scheme is used.

    ! Vertical flux of liquid water potential temperature
    w_th_l(i,kz) = -diff_sclr(i,kz)*grad_th_l(i,kz)
    ! Vertical flux of specific total water content
    w_q_t (i,kz) = -diff_sclr(i,kz)*grad_q_t(i,kz)

    ! Equilibrium (co)variances (production-dissipation balance, level 2 scheme)
    ! Liquid water potential temperature variance
    source(i,kz,ntt) = -2._wp*w_th_l(i,kz)*grad_th_l(i,kz)
    lin_term(i,kz,ntt) = -1._wp/(r_tau(i,kz)*tau_diss(i,kz))
    tt(i,kz) = -source(i,kz,ntt)/lin_term(i,kz,ntt)
    ! Specific total water content variance
    source(i,kz,nqq) = -2._wp*w_q_t(i,kz)*grad_q_t(i,kz)
    lin_term(i,kz,nqq) = -1._wp/(r_tau(i,kz)*tau_diss(i,kz))
    qq(i,kz) = -source(i,kz,nqq)/lin_term(i,kz,nqq)
    ! Temperature-humidity co-variance
    source(i,kz,nqt) = -w_th_l(i,kz)*grad_q_t(i,kz)-w_q_t(i,kz)*grad_th_l(i,kz)
    lin_term(i,kz,nqt) = -1._wp/(r_tau(i,kz)*tau_diss(i,kz))
    qt(i,kz) = -source(i,kz,nqt)/lin_term(i,kz,nqt)

    ! Clip TKE and scalar variances
    tke(i,kz) = MIN(MAX(tke(i,kz),tkemin_ts),tkemax_ini)
    tt(i,kz) = MIN(MAX(tt(i,kz),small),ttvarmax_ini)
    qq(i,kz) = MAX(qq(i,kz),small)

    ! Save eddy diffusion coefficients for the output
    ! Note that the diffusion coefficients at the first three levels above the surface
    ! are computed in the surface layer scheme;
    ! those are overwritten by the following lines.
    ! Diffusivity for scalars is computed above
    IF(PRESENT(tkvh)) THEN
      tkvh(i,kz) = diff_sclr(i,kz)
    END IF
    IF(PRESENT(tkvm)) THEN
      ! Stability function for momentum is taken to be constant
      tkvm(i,kz) = c_u*tau_e(i,kz)
    END IF

  END DO
END DO

!---------------------------------------------------------------------------------------------------

! Set the surface values of scalar (co)variances equal
! to their values at the first model level above the surface
! Note that 'tke(i,ke+1)' should not be set equal to 'tke(i,ke)'
! as 'tke(i,ke+1)' is determined within the surface-layer scheme.
! (In ICON, setting 'tke(i,ke+1)=tke(i,ke)' affects the model behaviour
! and may lead to model crash.)
DO i = i_start, i_end
  tt(i,ke+1) = tt(i,ke)
  qt(i,ke+1) = qt(i,ke)
  qq(i,ke+1) = qq(i,ke)
END DO

!---------------------------------------------------------------------------------------------------

! Set TKE, scalar (co)variances, and diffusion coefficients above the level 'k_st'
DO kz = 1, k_st-1
  DO i = i_start, i_end
    ! TKE and scalar (co)variances are equali to their valuas at 'k_st'
    tke(i,kz) = tke(i,k_st)
    tt(i,kz) = tt(i,k_st)
    qt(i,kz) = qt(i,k_st)
    qq(i,kz) = qq(i,k_st)
    IF(PRESENT(tkvh) .AND. PRESENT(tkvm)) THEN
      ! Diffusion coefficients are equali to their valuas at 'k_st'
      tkvh(i,kz) = tkvh(i,k_st)
      tkvm(i,kz) = tkvm(i,k_st)
    END IF
  END DO
END DO

!---------------------------------------------------------------------------------------------------

! Smooth 'tke' and scalar-(co)variances to avoid jagged initial profiles
! (array 'tau' is used as a placeholder)

smooth_ini: IF(l_smooth_ini) THEN

! 'tke'
DO kz = k_st, ke
  DO i = i_start, i_end
    tau(i,kz) = 0.25_wp*tke(i,kz-1) + 0.5_wp*tke(i,kz) + 0.25_wp*tke(i,kz+1)
  END DO
END DO
DO kz = k_st, ke
  DO i = i_start, i_end
    tke(i,kz) = tau(i,kz)
  END DO
END DO
! 'qt'
DO kz = k_st, ke
  DO i = i_start, i_end
    tau(i,kz) = 0.25_wp*qt(i,kz-1) + 0.5_wp*qt(i,kz) + 0.25_wp*qt(i,kz+1)
  END DO
END DO
DO kz = k_st, ke
  DO i = i_start, i_end
    qt(i,kz) = tau(i,kz)
  END DO
END DO
! 'tt'
DO kz = k_st, ke
  DO i = i_start, i_end
    tau(i,kz) = 0.25_wp*tt(i,kz-1) + 0.5_wp*tt(i,kz) + 0.25_wp*tt(i,kz+1)
  END DO
END DO
DO kz = k_st, ke
  DO i = i_start, i_end
    tt(i,kz) = tau(i,kz)
  END DO
END DO
! 'qq'
DO kz = k_st, ke
  DO i = i_start, i_end
    tau(i,kz) = 0.25_wp*qq(i,kz-1) + 0.5_wp*qq(i,kz) + 0.25_wp*qq(i,kz+1)
  END DO
END DO
DO kz = k_st, ke
  DO i = i_start, i_end
    qq(i,kz) = tau(i,kz)
  END DO
END DO

END IF smooth_ini

!---------------------------------------------------------------------------------------------------
! Standard deviation of linearized saturation deficit/excess (s-variable) at half levels for output
!---------------------------------------------------------------------------------------------------

rcld_opt: IF(PRESENT(rcld)) THEN

! 'rcld' is limited from below by a small value
DO kz = k_st, ke
  DO i = i_start, i_end
    rcld(i,kz) = (qq(i,kz)+P_th(i,kz)*P_th(i,kz)*tt(i,kz)-2._wp*P_th(i,kz)*qt(i,kz))/(Q_th(i,kz)*Q_th(i,kz))
    rcld(i,kz) = SQRT(MAX(rcld(i,kz),0._wp))
    rcld(i,kz) = MAX(rcld(i,kz),small)
  END DO
END DO

! 'rcld' at the surface is set equal to its value at the first model level above the surface
DO i = i_start, i_end
  rcld(i,ke+1) =rcld(i,ke)
END DO

! 'rcld' above the level 'k_st' is set to a small value
DO kz = 1, k_st-1
  DO i = i_start, i_end
    rcld(i,kz) = small
  END DO
END DO

END IF rcld_opt

!---------------------------------------------------------------------------------------------------
! Check initial profiles
!---------------------------------------------------------------------------------------------------

! Compute maximum values of SOMs
CheckIniProfiles: IF(l_dbg) THEN

kz_max_tke = 1
kz_max_tt = 1
kz_max_qq = 1
kz_max_qt = 1
tke_max = 0._wp
tt_max = 0._wp
qq_max = 0._wp
qt_maxmin = 0._wp

DO kz = 1, ke+1
  DO i = i_start, i_end
    ! tke
    IF(tke(i,kz) > tke_max) THEN
      kz_max_tke  = kz
      tke_max = tke(i,kz)
    END IF
    ! tt
    IF(tt(i,kz) > tt_max) THEN
      kz_max_tt  = kz
      tt_max = tt(i,kz)
    END IF
    ! qq
    IF(qq(i,kz) > qq_max) THEN
      kz_max_qq  = kz
      qq_max = qq(i,kz)
    END IF
    ! qt
    IF(ABS(qt(i,kz)) > ABS(qt_maxmin)) THEN
      kz_max_qt  = kz
      qt_maxmin = qt(i,kz)
    END IF
  END DO
END DO

! Save maximum TKE and other values
WRITE(*,20) kz_max_tke, tke_max, kz_max_tt, tt_max, kz_max_qq, qq_max, kz_max_qt, qt_maxmin
20 FORMAT('tkesv_init_END: kz_max_tke=', I3, '  TKE_max=', E12.5,  &
 &        '   kz_max_tt=', I3, '  TT_max=', E12.5,   &
 &        '   kz_max_qq=', I3, '  QQ_max=', E12.5,   &
 &        '   kz_max_qt=', I3, '  QT_maxmin=', E12.5)

END IF CheckIniProfiles

!---------------------------------------------------------------------------------------------------
! End calculations
!===================================================================================================

END SUBROUTINE init_turb_tkesv

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Prognostic variables of the TKESV scheme are initialized.
!!
!! First, the equilibrium TKE and the equilibrium scalar (co)variances are computed
!! from truncated equations for the second-order moments,
!! where the third-order transport and the time-rate-of-change terms are neglected.
!! To this end, somewhat simplified stability functions of the light version of the TKESV scheme
!! (TKESVlight) are used. Wihin the framework of TKESVlight, only "isotropic" shear production terms
!! are retained in the Reynolds-stress equation, whereas other mean-shear terms,
!! i.e., the products of the departure-from-isotropy tensor and the mean-velocity-gradient tensor
!! (its symmetric and anti-symmetric parts) are neglected.
!! The computation of the equilibrium values of the TKE and scalar (co)variances
!! is performed iteratively. During the first iteration (TKE is still unknown),
!! the simplest Blackadar formulation for the length scale is utilized.
!! A 0/1 approach is taken to account for the effect of clouds on the TKE and scalar
!! (co)variances, using the amount of cloud condensate that comes from the host model.
!! In ICON, it is computed with the aid of the grid-scale saturation adjustment procedure
!! that does not account for the sub-grid scale variability of temperature and humidity.
!! During the subsequent iterations, the Blackadar length scale is limited
!! by the buoyancy lenght scale (in stable stratification),
!! and a statistical cloud scheme is used to account for the effect of clouds.
!! The TKE is limited from below by a small value.
!! Both the TKE and the (magnitude of) scalar (co)variances are also limited from above.
!! Both lower and upper limits are ad hoc.
!! At the end of each iteration, the profiles of the TKE and of the scalar (co)variances
!! are smoothed, using a 0.25-0.50-0.25 three-point stencil.
!!
!! Both the number of iterations, used to compute equilibrium TKE and scalar (co)variances,
!! and the number of time steps, used to integrate the TKE and scalar (co)variance transport
!! equations, are specified in MODULE 'mo_data_tkesv'.
!!
!! Using the equilibrium values of the second-order moments computed as described above,
!! the transport equations for the TKE and scalar (co)variances are integrated
!! with the mean fields kept unchanged.
!! A few time steps are made. The resulting estimates of the TKE and
!! of the scalar (co)variances are used to inititialize the ICON run.
!!
!! N.B. The procedure described above can be referred to as
!! the "cold-start TKESV initialization procedure".
!! As the host model is cycled, a warm-start initialization procedure can be used instead, where
!! the values of the TKE and scalar (co)variances are taken from the end of previous model run.
!! A warm-start initialialization is a viable option if the data assimilation does not lead
!! to substantial changes of the mean fields.
!! This is (likely) the case if incremental analysis update is used over a large time window.
!! When abrupt changes of mean fields cannot be excluded,
!! a cold-start initialization is a better option, although the values of the TKE
!! and scalar (co)variances are available from (the end of) previous model run.
!!

SUBROUTINE init_light_turb_tkesv(ie, ke, i_start, i_end, dt, gz0, hhl, rdz_half,  &
                                 epr, u, v, t, qv, qc, rho,                       &
 &                               tke, tt, qt, qq, rcld, tkvm, tkvh)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

! Procedure arguments

! "(fl)" and "(hl)" indicate full levels and half levels, respectively.

! Input arguments

INTEGER, INTENT(IN) :: &
 &  ie               , & !< number of grid points in the horizontal direction
 &  ke               , & !< index of the lowest full model level
 &  i_start          , & !< start index of horizontal loop
 &  i_end                !< end index of horizontal loop

REAL (KIND=wp), INTENT(IN) :: &
 &  dt          !< time step [ s ]

REAL (KIND=wp), DIMENSION(:), INTENT(IN) :: &
 &  gz0         !< roughness length * g [ m^{2} s^{-2} ]

REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  hhl               !< height of model half levels       [ m ]
REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  rdz_half          !< inverse depth of half layers      [ m^{-1} ]
                      !< (inverse distance between adjacent full levels)

REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  epr          !< Exner pressure (fl)               [ - ]

REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  u        , & !< zonal wind component (fl)         [ m s^{-1} ]
 &  v        , & !< meridional wind component (fl)    [ m s^{-1} ]
 &  t        , & !< absolute temperature (fl)         [ K ]
 &  qv       , & !< specific humidity (fl)            [ Kg Kg^{-1} ]
 &  qc       , & !< specific cloud water content (fl) [ Kg Kg^{-1} ]
 &  rho          !< total density of air (fl)         [ Kg m^{-3} ]

! Output arguments
! (note that TKE has 'INTENT(INOUT)' since 'tke(i,ke+1)' is not handled
! by the TKESV initialization routines)

REAL(KIND=wp), DIMENSION(:,:), INTENT(INOUT) :: &
 &  tke          !< TKE (hl)                              [ m^{2} s^{-2} ]

REAL(KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 &  tt       , & !< temperature variance (hl)             [ K^{2} ]
 &  qq       , & !< humidity variance (hl)                [ (Kg Kg^{-1})^{2} ]
 &  qt           !< temperature-humidity covariance (hl ) [ K (Kg Kg^{-1}) ]

! Output optional arguments

REAL (KIND=wp), DIMENSION(:,:), OPTIONAL, INTENT(OUT) :: &
 &  rcld         !< standard deviation of linearized      [ Kg Kg^{-1} ]
                 !< saturation deficit/excess (s-variable) (hl)

REAL (KIND=wp), DIMENSION(:,:), OPTIONAL, INTENT(OUT) :: &
 &  tkvm      , & !< diffusion coefficient for mean velocity (hl)  [ m^{2} s^{-1} ]
 &  tkvh          !< diffusion coefficient for mean scalars (hl)   [ m^{2} s^{-1} ]

!===================================================================================================

! Local paramaters

! Indices of TKE and scalar (co)variances
INTEGER, PARAMETER :: &
 &  numvar = 4      , & !< number of prognostic variables handled during the initialization
 &  ntke = 1        , & !< index of TKE
 &  ntt = 2         , & !< index of temperature variance
 &  nqt = 3         , & !< index of temperature-humidity covariance
 &  nqq = 4             !< index of humidity variance

! Security parameters
REAL(KIND=wp), PARAMETER ::     &
 &  tkemax_ini   = 1.0E+02_wp , &  !< Maximum value of TKE at the initialization [ m^{2} s^{-2} ]
 &  ttvarmax_ini = 1.0E+02_wp      !< Maximum value of temperature variance at the initialization [ K^{2} ]

! Logical switches
LOGICAL, PARAMETER :: &
 &  l_dbg = .FALSE.            , & !< Logical switch for debugging
 &  l_smooth_ini = .TRUE.          !< .TRUE. means that profiles of the TKE and scalar (co)variances
                                   !< are smoothed

!===================================================================================================

! Local variables

! Variables used to call model abort if errors are encountered
CHARACTER(len=256) :: &
 &  nameerr         , &  !< name of procedure where an error occurs
 &  texterr              !< error/warning message text

! Variables used for debugging
INTEGER :: &
 &  kz_max_tke , &   !<
 &  kz_max_tt  , &   !<
 &  kz_max_qq  , &   !<
 &  kz_max_qt        !<
REAL(KIND=wp) :: &
 &  tke_max    , & !<
 &  tt_max     , & !<
 &  qq_max     , & !<
 &  qt_maxmin      !<

INTEGER :: &
 &  i_iter     , & !< loop index (iteration counter)
 &  kz         , & !< loop index (vertical)
 &  i          , & !< loop index (horizontal)
 &  nvar           !< loop index (variables)

! Storage variables
INTEGER ::       &
 &  istr_1         !<
REAL(KIND=wp) :: &
 &  str_01     , & !<
 &  str_02     , & !<
 &  str_03     , & !<
 &  str_04         !<

! Variables used to compute fractional cloud cover, buoyancy flux, and related quantities
REAL(KIND=wp) :: &
 &  q_s          , & !< saturated specific humidity [ - ]
 &  dqsdt_at_tl  , & !< d q_s /d T [ K^{-1} ]
 &  A_th         , & !< thermodynamic factor [ K ]
 &  dq           , & !< linearized saturation deficit/excess [-]
 &  sig          , & !< standard deviation of linearized saturation deficit/excess [-]
 &  q1           , & !< normalized standard deviation of linearized saturation deficit/excess [-]
 &  cld_intrp        !< cloud fraction intrpolated from full levels to half levels [ - ]

! Variables used to compute equilibrium TKE
REAL(KIND=wp) :: &
 & discr       , & !< discriminant of quatratic equation for the equilibrium TKE [ m^{4} s^{-4} ]
 & tke2stbl        !< equilibrium TKE without sharp cut-off in stable stratification [ m^{2} s^{-2} ]

! Vertical grid related quantities
REAL (KIND=wp), DIMENSION(ie,ke) :: &
!_nu &  rdz_half   , & !< reciprocal of the vertical increment of half levels [ m^{-1} ]
 &  hwght          !< weights used to interpolate full-level quantities to half levels [ - ]

! Scalar fields (full levels)
REAL(KIND=wp), DIMENSION(ie,ke) :: &
 &  q_t        , & !< total water specific humidity [ - ] ([ Kg Kg^{-1} ])
 &  th         , & !< potential temperature [ K ]
 &  t_l        , & !< liquid water absolute temperature [ K ]
 &  th_l       , & !< liquid water potential temperature [ K ]
 &  q_l_sgs    , & !< specific cloud water content [ - ] ([ Kg Kg^{-1} ])
                   !< (computed with due regard for SGS variability of temperature and humidity)
 &  temp_sgs   , & !< absolute temperature with due regard for fractional cloudiness [ K ]
 &  th_sgs     , & !< potential temperature with due regard for fractional cloudiness [ K ]
 &  svar       , & !< s-variable [-]
 &  cld            !< (fractional) cloud cover [ - ]

! Vertical gradients and related quantities (half levels)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  grad_th_l , & !< vertical gradient of liquid water potential temperature [ K m^{-1} ]
 &  grad_q_t  , & !< vertical gradient of total water specific humidity [ m^{-1} ]
 &  grad_u    , & !< vertical gradient of u-component of velocity [ s^{-1} ]
 &  grad_v    , & !< vertical gradient of v-component of velocity [ s^{-1} ]
 &  S2        , & !< square of mean velocity shear [ s^{-2} ]
 &  N2        , & !< square of buoyancy frequency [ s^{-2} ]
 &  Pt            !< square of turbulence potential energy [ m^{4} s^{-4} ]


! Various quantities in the second-moment equatios (half levels)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  rho_hl    , & !< air density at half levels [ Kg m^{-3} ]
 &  beta      , & !< buoyancy parameter [ m s^{-2} K^{-1} ]
 &  P_th      , & !< thermodynamic factor [ K^{-1} ]
 &  Q_th      , & !< thermodynamic factor [ - ]
 &  ss        , & !< s-variable variance [-]
 &  f_ng      , & !< factor in non-Gaussian correction in the formulations of
                  !< of the buoyancy terms in the (co)variance equations [ - ]
 &  dry_part  , & !< interpolation coefficients for partially cloudy atmosphere [ - ]
 &  wet_part  , & !< interpolation coefficients for partially cloudy atmosphere [ K ]
 &  c_eps_var     !< "Constant" in the dissipation term in the TKE equation
                  !< (different values for stably and unstably stratified layers are used,
                  !< or, alternatively, an interpolation between the two limiting values)

! Length and time scales, equilibrium TKE, stability functions, etc. (half levels)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  length              , & !< turbulence lengths scale [ m ]
 &  tau_diss            , & !< TKE dissipation time scale [ s ]
 &  tke2                , & !< TKE of the level 2.p scheme [ m^{2} s^{-2} ]
 &  l2S2                , & !< square of turbulence lengths scale times square of mean velocity shear [ m^{2} s^{-2} ]
 &  l2N2                , & !< square of turbulence lengths scale times square of buoyancy frequency [ m^{2} s^{-2} ]
 &  stab_mom            , & !< stability function for momentum [-]
 &  stab_sclr           , & !< stability function for scalars, gradient part [-]
 &  stab_sclr_ng            !< stability function for scalars, non-gradient part [-]

! Arrays used to set-up transport equations for TKE and scalar (co)variances
! Diffusion coefficients for TKE and scalar (co)variances (full levels)
REAL (KIND=wp), DIMENSION(ie,ke) :: &
 &  diff_tke                      , & !< diffusion coefficient for TKE [ m^{2} s^{-1} ]
 &  diff_sv                           !< diffusion coefficient for scalar (co)variances [ m^{2} s^{-1} ]
! Diffusion coefficients for mean velocity and mean scalars (half levels)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  diff_vel                        , & !< diffusion coefficient for mean velocity [ m^{2} s^{-1} ]
 &  diff_scl                            !< diffusion coefficient for mean scalars [ m^{2} s^{-1} ]
! Vertical fluxes of momentum and scalars and related quantities (half levels)
REAL (KIND=wp), DIMENSION(ie,ke+1) :: &
 &  w_th_l                          , & !< vertical flux of liquid water potential temperature [ K m s^{-1} ]
 &  w_q_t                           , & !< vertical flux of total water content [ m s^{-1} ]
 &  w_th_v                          , & !< vertical flux of virtual temperature [ K m s^{-1} ]
 &  u_w                             , & !< vertical flux of zonal momentum component [ m^{2} s^{-2} ]
 &  v_w                                 !< vertical flux of meridional momentum component [ m^{2} s^{-2} ]

! Arrays used to solve tridiagonal linear equation systems
REAL (KIND=wp), DIMENSION(ie,numvar) :: &
 &  lower                             , & !< array used to set lower b.c. (surface) [ ]
 &  upper                                 !< array used to set upper b.c. ('kz=k_st') [ ]
REAL (KIND=wp), DIMENSION(ie,ke) :: &
 &  a                             , & !< sweep coefficient [ ]
 &  b                             , & !< sweep coefficient [ ]
 &  c                             , & !< sweep coefficient [ ]
 &  f                                 !< sweep coefficient [ ]
REAL (KIND=wp), DIMENSION(ie,ke,numvar) :: &
 &  input_field                          , & !< variable being considered             [ ]
 &  source                               , & !< respective source term                [ ]
 &  lin_term                                 !< respective coefficient of linear term [ ]
REAL (KIND=wp), DIMENSION(ie,ke,numvar) :: &
 &  output_field                             !< solution of linear system [ ]

!===================================================================================================
! Start calculations
!---------------------------------------------------------------------------------------------------

! The amount of cloud condensate 'qc' from the host model must be zero
! above the level 'kstart_moist' (see 'mo_turb_tkesv').
! The buoyancy parameter 'beta' is computed with the potential temperature 'th',
! and the dissipation time scale ratio is taken to be constant.

!---------------------------------------------------------------------------------------------------
! Consistency check, terminate model integration if errors are encountered
!---------------------------------------------------------------------------------------------------

! Index of vertical level above which turbulent mixing is ignored
IF(k_st < 2) THEN
  WRITE(nameerr,*) "TKESV, init_light_turb_tkesv"
  WRITE(texterr,*) "k_st < 2 but it should be 2 or greater"
  CALL finish(TRIM(nameerr), TRIM(texterr))
END IF

!---------------------------------------------------------------------------------------------------
! Vertical grid and related quantities
!---------------------------------------------------------------------------------------------------

! The primary vertical grid, i.e., the height of model half levels 'hhl',
! is passed to the TKESV scheme as an input field.
! The full levels are half-way between the half levels.
! In the TKESV scheme is used outside ICON, the quantities related to the primary grid
! must be specified by a user (see 'rdz_half' below).
! In the TKESV scheme is used within ICON, pre-computed ICON fields are used.

! Vertical grid related quantities
! ('hwght' at 'kz=1' is undefined, it is not needed)
DO kz = 2, ke
  DO i = i_start, i_end
    str_01 = hhl(i,kz-1)-hhl(i,kz+1)
    ! 'rdz_half' is used to compute vertical gradients of full-level quantities
    ! rdz_half(i,kz) = 2._wp/str_01
    ! 'hwght' is used to interpolate quantities defined at full levels to half levels
    hwght(i,kz) = (hhl(i,kz)-hhl(i,kz+1))/str_01
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Compute several thermodynamic quantities handled by the TKESV scheme
! (these quantities are independent of the second-order moments)
!---------------------------------------------------------------------------------------------------

! Quantities are at full levels, except for 'beta' that is at half levels
! (note that the loop starting index is 1)
DO kz = 1, ke
  DO i = i_start, i_end
    ! Total water specific humidity
    q_t(i,kz) = qv(i,kz)+qc(i,kz)
    ! Potential temperature
    th(i,kz) = t(i,kz)/epr(i,kz)
    ! Liquid water absolute temperature
    t_l(i,kz) = t(i,kz)-alvdcp*qc(i,kz)
    ! Liquid water potential temperature
    th_l(i,kz) = t_l(i,kz)/epr(i,kz)
    ! 'str_01' is the actual pressure computed with the Exner pressure
    str_01 = p0ref*EXP(cpd_o_rd*LOG(MAX(epr(i,kz),small)))
    ! N.B. Mixed phase can be considered using interpolation between 'sat_pres_water' and 'sat_pres_ice'
    ! Saturation specific humidity at 't_l'
    q_s = spec_humi(sat_pres_water(t_l(i,kz)), str_01)
    ! Derivative "d qs(T_l)/d T"
    dqsdt_at_tl = dqsatdT(q_s, t_l(i,kz))
    ! Thermodynamic factor
    str_02 = 1._wp+alvdcp*dqsdt_at_tl
    ! Linearized saturation deficit/excess (s-variable)
    svar(i,kz) = (q_t(i,kz)-q_s)/str_02
    ! Buoyancy parameter (note that 'beta' is positive) is computed with 'th' interpolated to half levels
    ! (except for the uppermost level)
    istr_1 = MAX(kz-1,1)
    str_03 = MERGE(th(i,kz)+(th(i,istr_1)-th(i,kz))*hwght(i,kz), th(i,kz), (kz > 1))
    beta(i,kz) = grav/str_03
  END DO
END DO

! Vertical gradients of mean quantities, square of mean velocity shear, thermodynamic factors
! Quantities are at half levels (surface values are not required)
DO kz = k_st, ke
  DO i = i_start, i_end
    grad_u(i,kz) = (u(i,kz-1)-u(i,kz))*rdz_half(i,kz)
    grad_v(i,kz) = (v(i,kz-1)-v(i,kz))*rdz_half(i,kz)
    grad_th_l(i,kz) = (th_l(i,kz-1)-th_l(i,kz))*rdz_half(i,kz)
    grad_q_t(i,kz) = (q_t(i,kz-1)-q_t(i,kz))*rdz_half(i,kz)
    S2(i,kz) = grad_u(i,kz)*grad_u(i,kz)+grad_v(i,kz)*grad_v(i,kz)
    ! Density interpolated linearly between the full levels
    rho_hl(i,kz) = rho(i,kz)+(rho(i,kz-1)-rho(i,kz))*hwght(i,kz)
    ! Exner pressure interpolated linearly between full levels
    str_01 = epr(i,kz)+(epr(i,kz-1)-epr(i,kz))*hwght(i,kz)
    ! Pressure from Exner pressure
    str_02 = p0ref*EXP(cpd_o_rd*LOG(MAX(str_01,small)))
    ! Liquid water absolute temperature interpolated linearly between full levels
    str_03 = t_l(i,kz)+(t_l(i,kz-1)-t_l(i,kz))*hwght(i,kz)
    ! N.B. Mixed phase can be considered using interpolation between 'sat_pres_water' and 'sat_pres_ice'
    ! Saturation specific humidity
    q_s = spec_humi(sat_pres_water(str_03),str_02)
    ! Derivative "d qs(T_l)/d T"
    dqsdt_at_tl = dqsatdT(q_s,str_03)
    ! Thermodynamic factors
    P_th(i,kz) = str_01*dqsdt_at_tl
    Q_th(i,kz) = 1._wp+alvdcp*dqsdt_at_tl
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Begin iteration loop
!---------------------------------------------------------------------------------------------------

iteration_loop: DO i_iter=1, niter_init_alg + niter_init_dif

!---------------------------------------------------------------------------------------------------
! Saturation adjustment and clouds
!---------------------------------------------------------------------------------------------------

! Quantities are at full levels (note that the vertical loop starting index is 1)

Iter_Number: IF(i_iter == 1) THEN
  ! During the first iteration, specific cloud water content that comes from the host model is used.
  ! In ICON, 'qc' is computed with the aid of the grid-scale saturation adjustment procedure
  ! that does not account for the SGS variability of temperature and humidity (a 1/0 cloud scheme).

  DO kz = 1, ke
    DO i = i_start, i_end
      ! '*_sgs' quantities are the same as the respective quantities based on grid-scale 'qc'
      q_l_sgs(i,kz) = qc(i,kz)
      temp_sgs(i,kz) = t(i,kz)
      th_sgs(i,kz) = th(i,kz)
      ! Cloud fraction (0/1 approach)
      cld(i,kz) = MERGE(1._wp, 0._wp, (qc(i,kz) > small))
      ! During the first iteration, a 0/1 cloud scheme is used and 'f_ng' is equal to 1
      f_ng(i,kz) = 1._wp
    END DO
  END DO

ELSE Iter_Number
  ! During the subsequent iterations, a statistical cloud scheme is used.

  ! Variance of s-variable at half levels
  DO kz = k_st, ke
    DO i = i_start, i_end
      ss(i,kz) = (qq(i,kz)+P_th(i,kz)*P_th(i,kz)*tt(i,kz)-2._wp*P_th(i,kz)*qt(i,kz))  &
       &       / (Q_th(i,kz)*Q_th(i,kz))
      ss(i,kz) = MAX(ss(i,kz),small)
    END DO
  END DO
  ! Standard deviation of s-variable at full levels ('rcld' is used but its value at 'ke+1' is not required)
  DO kz = k_st, ke
    DO i = i_start, i_end
      ! 'ss' at the surface is taken to be equal to 'ss' at the first model level above the surface
      str_01 = MERGE(ss(i,kz+1), ss(i,kz), (kz < ke))
      rcld(i,kz) = SQRT(0.5_wp*(ss(i,kz)+str_01))
    END DO
  END DO
  ! Fractional cloud cover and the amount of cloud condensate (full levels),
  ! a quasi-Gaussian scheme is used by default
  Cloud_Schemes: SELECT CASE(i_sgscld)
  CASE(iBechtold) Cloud_Schemes
    ! Quasi-Gaussian scheme with exponential-tail formulation at (strong) grid-scale undersaturation,
    ! the Bechtold et al. (1995) version
    CALL sgscld_b95(k_st, ke, i_start, i_end, svar, rcld, q_t,  & !< In
     &              cld, q_l_sgs)                                 !< Out
  CASE DEFAULT Cloud_Schemes
    ! Quasi-Gaussian scheme
    CALL sgscld_gauss(k_st, ke, i_start, i_end, svar, rcld, q_t,  & !< In
     &                cld, q_l_sgs)                                 !< Out
  END SELECT Cloud_Schemes
  ! Absolute temperature and potential temperature with due regad for fractional cloudiness (full levels)
  DO kz = k_st, ke
    DO i = i_start, i_end
      ! Absolute temperature (full levels)
      temp_sgs(i,kz) = t_l(i,kz)+alvdcp*q_l_sgs(i,kz)
      ! Potential temperature (full levels)
      th_sgs(i,kz)   = temp_sgs(i,kz)/epr(i,kz)
    END DO
  END DO
  ! Compute non-Gaussian factor
  NonGauss_Factor: SELECT CASE(i_sgscld)
  CASE(iBechtold) NonGauss_Factor
    ! 'f_ng' computed with the Bechtold et al. (1995) scheme (half levels)
    DO kz = k_st, ke
      DO i = i_start, i_end
        ! Exner pressure interpolated linearly between the full levels
        str_01 = epr(i,kz)+(epr(i,kz-1)-epr(i,kz))*hwght(i,kz)
        ! Pressure from Exner pressure
        str_02 = p0ref*EXP(cpd_o_rd*LOG(MAX(str_01,small)))
        ! Liquid water temperature at half levels
        str_03 = t_l(i,kz)+(t_l(i,kz-1)-t_l(i,kz))*hwght(i,kz)
        ! N.B. Mixed phase can be considered using interpolation between 'sat_pres_water' and 'sat_pres_ice'
        ! Saturation specific humidity at 't_l'
        q_s = spec_humi(sat_pres_water(str_03),str_02)
        ! Specific total water content at half levels
        str_04 = q_t(i,kz)+(q_t(i,kz-1)-q_t(i,kz))*hwght(i,kz)
        ! Linearized saturation deficit/excess
        dq  = (str_04-q_s)/Q_th(i,kz)
        ! Standard deviation of s-variable
        sig = SQRT(ss(i,kz))
        ! Compute non-Gaussian factor
        IF(sig > small) THEN
          ! Normalized linearized saturation deficit/excess
          q1 = dq/sig
          f_ng(i,kz) = MERGE(1.0_wp+(1.0_wp-q_crit_exp)*q1/q_crit_exp, 2.0_wp-q1, (q1 > q_crit_exp))
        ELSE
          ! If SGS fluctuations of 's' are negligible ('sig' is very small), use 0/1 approach
          f_ng(i,kz) = MERGE(1._wp, 0._wp, (dq > 0._wp))
        END IF
      END DO
    END DO
  CASE DEFAULT NonGauss_Factor
    ! By default 'f_ng=1' (that corresponds to quasi-Gaussian formulations)
    DO kz = k_st, ke
      DO i = i_start, i_end
        f_ng(i,kz) = 1._wp
      END DO
    END DO
  END SELECT NonGauss_Factor

END IF Iter_Number

!---------------------------------------------------------------------------------------------------
! Interpolation coefficients for partially cloudy atmosphere, buoyancy frequency
!---------------------------------------------------------------------------------------------------

! Quantities are at half levels (surface values are not required)

DO kz = k_st, ke
  DO i = i_start, i_end
    ! Specific total water content at half levels
    str_01 = q_t(i,kz)+(q_t(i,kz-1)-q_t(i,kz))*hwght(i,kz)
    ! Potential temperature at half levels
    str_02 = th_sgs(i,kz)+(th_sgs(i,kz-1)-th_sgs(i,kz))*hwght(i,kz)
    ! Absolute temperature at half levels
    str_03 = temp_sgs(i,kz)+(temp_sgs(i,kz-1)-temp_sgs(i,kz))*hwght(i,kz)
    ! Specific cloud water content at half levels
    str_04 = q_l_sgs(i,kz)+(q_l_sgs(i,kz-1)-q_l_sgs(i,kz))*hwght(i,kz)
    ! Thermodynamic factor
    A_th = (str_02/str_03)*alvdcp*(1._wp+(Rvd-1._wp)*str_01-Rvd*str_04)-Rvd*str_02
    ! Cloud fraction interpolated linearly between full levels
    cld_intrp = cld(i,kz)+(cld(i,kz-1)-cld(i,kz))*hwght(i,kz)
    ! Interpolation coefficients between "dry" and "wet" limits
    str_03 = MIN(f_ng(i,kz)*cld_intrp, 1._wp)
    dry_part(i,kz) = 1._wp + (Rvd-1._wp)*str_01 - Rvd*str_04 - str_03*A_th*P_th(i,kz)/Q_th(i,kz)
    wet_part(i,kz) = (Rvd-1._wp)*str_02                    + str_03*A_th/Q_th(i,kz)
  END DO
END DO

! Brent-Vaisala frequency, "constant" in the dissipation term in the TKE equation (half levels)
DO kz = k_st, ke
  DO i = i_start, i_end
    ! Square of Brent-Vaisala frequency
    N2(i,kz) = beta(i,kz)*(grad_th_l(i,kz)*dry_part(i,kz)+grad_q_t(i,kz)*wet_part(i,kz))
    ! Different values of 'c_eps_var' in stable and unstable stratification are used
    c_eps_var(i,kz) = MERGE(c_eps_ssl, c_eps, (N2(i,kz) > 0._wp))
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Turbulent length scale.
! The simplest Blackadar formulation of the lenght scale is used during the first itration
! (since the TKE is not yet determined, no formulation incorporating TKE can be used).
! During susequent iterations, the length scale is limited by the buoyancy length scale
! in stable stratification.
!---------------------------------------------------------------------------------------------------

! Quantities are at half levels (surface values are not required)
DO kz = k_st, ke
  DO i = i_start, i_end
    ! Ad hoc tuning of length scale (see comments in 'mo_data_tkesv')
    str_01 = akt*(hhl(i,kz)-hhl(i,ke+1)) + lz0flag*akt*gz0(i)/grav
    length(i,kz) = str_01*l_inf/(str_01+l_inf)
    ! Buoyancy lenght-scale limitation
    IF((i_iter > 1) .AND. (N2(i,kz) > 0._wp)) THEN
      str_02 = SQRT(tke(i,kz))
      str_03 = length(i,kz)*N2(i,kz)/c_n+str_02
      length(i,kz) = length(i,kz)*str_02/MAX(str_03,small)
    END IF
  END DO
END DO

! Quantities that enter diffusion equations
IF(i_iter > niter_init_alg) THEN
  DO kz = k_st, ke
    DO i = i_start, i_end
      str_02 = SQRT(tke(i,kz))
      str_04 = length(i,kz)/(MAX(str_02,small)*c_eps_var(i,kz))
      tau_diss(i,kz) = MERGE(tau_ri_ref, str_04, (str_04 < small))
    END DO
  END DO
END IF

!---------------------------------------------------------------------------------------------------
! Compute equilibrium TKE and scalar (co)variances (half levels)
!---------------------------------------------------------------------------------------------------

tke_sv_alg: IF(i_iter <= niter_init_alg) THEN

! Auxiliary quantities
DO kz = k_st, ke         ! Vertical loop
  DO i = i_start, i_end   ! Horizontal loop
    str_01 = length(i,kz)*length(i,kz)
    l2S2(i,kz) = str_01*S2(i,kz)
    ! 'N2' is positive in stable stratification
    l2N2(i,kz) = str_01*N2(i,kz)
  END DO  ! End of horizontal loop
END DO  ! End of vertical loop

! Equilibrium TKE
DO kz = k_st, ke          ! Vertical loop
  DO i = i_start, i_end    ! Horizontal loop
    str_01 = c_eps_var(i,kz)*c_eps_var(i,kz)
    ! Discriminant of the quadratic equation for the equilibrium TKE
    discr = (cu_lt*Ctt-cs1_lt*cs2_lt)*(cu_lt*Ctt-cs1_lt*cs2_lt)*l2S2(i,kz)*l2S2(i,kz)  &
     &    + ((1._wp/3._wp)*c1_lt+c2_lt+2._wp*crtau_ts*cb_lt)                           &
     &    * ((1._wp/3._wp)*c1_lt+c2_lt+2._wp*crtau_ts*cb_lt)*l2N2(i,kz)*l2N2(i,kz)     &
     &    - (cl4S2N2_lt+cl4S2N2_tke2_lt)*l2S2(i,kz)*l2N2(i,kz)
    ! Equilibrium TKE
    tke2(i,kz) = (0.5_wp/str_01)*((cu_lt*Ctt+cs1_lt*cs2_lt)*l2S2(i,kz)         &
     &          - ((7._wp/3._wp)*c1_lt+c2_lt+2._wp*crtau_ts*cb_lt)*l2N2(i,kz)  &
     &          + SQRT(MAX(discr,0.0_wp)))
    tke2(i,kz) = MAX(tkemin_ts, tke2(i,kz))
    ! Limit TKE by an apprroximate solution of the equilibrium TKE equation
    ! to avoid sharp TKE cut-off in stable stratification
    IF(l2N2(i,kz) > 0.0_wp) THEN
      discr = 4._wp*(cu_lt*Ctt)*(cu_lt*Ctt)*l2S2(i,kz)*l2S2(i,kz)                     &
       &    + ((4._wp/3._wp)*c1_lt+c2_lt+2._wp*crtau_ts*cb_lt)                        &
       &    * ((4._wp/3._wp)*c1_lt+c2_lt+2._wp*crtau_ts*cb_lt)*l2N2(i,kz)*l2N2(i,kz)
      tke2stbl = (0.5_wp/str_01)                                                &
       &       * (-((4._wp/3._wp)*c1_lt+c2_lt+2._wp*crtau_ts*cb_lt)*l2N2(i,kz)  &
       &       + SQRT(discr))
      tke2(i,kz) = MAX(tke2stbl, tke2(i,kz))
    END IF
    ! Clip equilibrium TKE
    tke2(i,kz) = MIN(tke2(i,kz),tkemax_ini)
  END DO  ! End of horizontal loop
END DO  ! End of vertical loop

! Scalar (co)variances, clipping
DO kz = k_st, ke
  DO i = i_start, i_end
    ! Set TKE to equilibrium TKE
    tke(i,kz) = tke2(i,kz)
    ! Stability parameters
    str_01 = c_eps_var(i,kz)*c_eps_var(i,kz)
    str_02 = l2N2(i,kz)/(str_01*tke(i,kz))
    str_03 = l2S2(i,kz)/(str_01*tke(i,kz))
    ! Denominator of stability functions
    str_04 = (1._wp+c1_lt*str_02)*(1._wp+((4._wp*c1_lt/3._wp)+2._wp*crtau_ts*cb_lt)*str_02)  &
     &     - cs1_lt*cs2_lt*str_03
    ! Scalar stability function
    stab_sclr(i,kz) = (c2_lt*(1._wp+c1_lt*str_02)+(cu_lt*cs2_lt)*str_03)/str_04
    ! Momentum stability function
    stab_mom(i,kz) = cu_lt*Ctt*(1._wp                                                          &
     &             + ((4._wp*c1_lt/3._wp)-(c1_lt*c2_lt*cs1_lt/cu_lt)+(2._wp*crtau_ts*cb_lt))*str_02  &
     &               - cs1_lt*cs2_lt*str_03)/str_04
    ! Scalar (co)variances
    str_04 = (2._wp*crtau_ts/str_01)*stab_sclr(i,kz)*length(i,kz)*length(i,kz)
    tt(i,kz) = str_04*grad_th_l(i,kz)*grad_th_l(i,kz)
    qq(i,kz) = str_04*grad_q_t(i,kz)*grad_q_t(i,kz)
    qt(i,kz) = str_04*grad_q_t(i,kz)*grad_th_l(i,kz)
    ! Clip scalar variances
    tt(i,kz) = MIN(MAX(tt(i,kz),small),ttvarmax_ini)
    qq(i,kz) = MAX(qq(i,kz),small)
  END DO
END DO

END IF tke_sv_alg

!---------------------------------------------------------------------------------------------------
! Compute TKE and scalar (co)variances by integrating second-moment equations
!---------------------------------------------------------------------------------------------------

tke_sv_difeq: IF(i_iter > niter_init_alg) THEN

! Length and time scales at the surface
DO i = i_start, i_end
  length(i,ke+1) = lz0flag*akt*gz0(i)/grav
  tau_diss(i,ke+1) = length(i,ke+1)/(MAX(SQRT(tke(i,ke+1)),small)*c_eps_var(i,ke))
END DO

! Stability functions for momentum and scalars
! TPE (squared)
DO kz = k_st, ke
  DO i = i_start, i_end
    str_01 = tt(i,kz)*dry_part(i,kz) + qt(i,kz)*wet_part(i,kz)
    str_02 = qt(i,kz)*dry_part(i,kz) + qq(i,kz)*wet_part(i,kz)
    str_03 = str_01*dry_part(i,kz) + str_02*wet_part(i,kz)
    Pt(i,kz) = length(i,kz)*length(i,kz)*beta(i,kz)*beta(i,kz)*MAX(str_03,ctlmin_ts)
  END DO
END DO
! Stability functions (note the sign of 'N2')
CALL stabfun_tkesv_light(ie, ke, k_st, i_start, i_end,                                       &
  &                       c_eps_var(:,:), tke(:,:), length(:,:), S2(:,:), -N2(:,:), Pt(:,:),  &
  &                       tke2(:,:), stab_mom(:,:), stab_sclr(:,:), stab_sclr_ng(:,:))

! Diffusion coefficients for mean quantities (half levels)
! and for the second-order moments (full levels)
DO kz = k_st, ke
  DO i = i_start, i_end
    ! Ad hoc tuning of stability functions for ICON global (c/o EM)
    stab_mom(i,kz) = MERGE(0.4_wp*stab_mom(i,kz), stab_mom(i,kz), (N2(i,kz) > 0._wp))
    stab_sclr(i,kz) = MERGE(2._wp*stab_sclr(i,kz), stab_sclr(i,kz), (N2(i,kz) < 0._wp))
    ! Diffusivities at half levels
    str_01 = tau_diss(i,kz)*tke(i,kz)
    diff_vel(i,kz) = str_01*stab_mom(i,kz)
    diff_scl(i,kz) = str_01*stab_sclr(i,kz)
    ! Diffusivities at full levels
    str_02 = 0.5_wp*(str_01+tau_diss(i,kz+1)*tke(i,kz+1))
    diff_tke(i,kz) = c_e*str_02
    diff_sv(i,kz) = c_t2*str_02
  END DO
END DO

! Fluxes of momentum and scalars (half levels)
DO kz = k_st, ke
  DO i = i_start, i_end
    ! Fluxes of momentum
    u_w(i,kz) = -diff_vel(i,kz)*grad_u(i,kz)
    v_w(i,kz) = -diff_vel(i,kz)*grad_v(i,kz)
    ! Factor in the non-gradient part of the expressions for scalar fluxes
    str_01 = stab_sclr_ng(i,kz)*tau_diss(i,kz)*beta(i,kz)
    ! Covariances with virtual potential temperature
    str_02 = tt(i,kz)*dry_part(i,kz) + qt(i,kz)*wet_part(i,kz)
    str_03 = qt(i,kz)*dry_part(i,kz) + qq(i,kz)*wet_part(i,kz)
    ! Vertical flux of liquid water potential temperature
    w_th_l(i,kz) = -diff_scl(i,kz)*grad_th_l(i,kz) + str_01*str_02
    ! Vertical flux of total water content
    w_q_t (i,kz) = -diff_scl(i,kz)*grad_q_t (i,kz) + str_01*str_03
    ! Vertical flux of virtual potential temperature
    w_th_v (i,kz) = w_th_l(i,kz)*dry_part(i,kz) + w_q_t(i,kz)*wet_part(i,kz)
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Setup of diffusion equation for TKE
!---------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    input_field(i,kz,ntke) = tke(i,kz)
    source(i,kz,ntke) = -u_w(i,kz)*grad_u(i,kz)-v_w(i,kz)*grad_v(i,kz)+beta(i,kz)*w_th_v(i,kz)
    lin_term (i,kz,ntke) = -1._wp /tau_diss(i,kz)
    ! Diffusion coefficient for TKE is computed above
  END DO
END DO

! Boundary conditions for the TKE
DO i = i_start, i_end
  ! Neumann b.c. at the surface, vertical gradient (flux) of TKE is set to zero
  ! (Note that Dirichlet lower b.c. is not used since the surface friction velocity
  ! is not necessarily known during the initialization.)
  lower(i,ntke) = 0._wp
  ! Dirichlet upper b.c., TKE is set to its minimum value;
  ! this b.c. prevents accumulation of TKE near the level 'k_st'.
  upper(i,ntke) = tkemin_ts
END DO

!---------------------------------------------------------------------------------------------------
! Setup of diffusion equation for the liquid water potential temperature variance
!---------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    input_field(i,kz,ntt) = tt(i,kz)
    source(i,kz,ntt) = -2._wp*w_th_l(i,kz)*grad_th_l(i,kz)
    lin_term(i,kz,ntt) = -1._wp/(crtau_ts*tau_diss(i,kz))
    ! Diffusion coefficient for 'tt' is computed above
  END DO
END DO

DO i = i_start, i_end
  ! Neumann b.c. at the surface, vertical gradient (flux) of tt' is set to zero
  ! (Note that Dirichlet lower b.c. is not used since the surface fluxes
  ! are not necessarily known during the initialization.)
  lower(i,ntt) = 0._wp
  ! Dirichlet upper b.c., 'tt' is set to its minimum value;
  ! this b.c. prevents accumulation of 'tt' near the level 'k_st'.
  upper(i,ntt) = small
END DO

!---------------------------------------------------------------------------------------------------
! Setup of diffusion equation
! for the total water content - liquid water potential temperature covariance
!---------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    input_field(i,kz,nqt) = qt(i,kz)
    source  (i,kz,nqt) = -w_th_l(i,kz)*grad_q_t(i,kz)-w_q_t(i,kz)*grad_th_l(i,kz)
    lin_term(i,kz,nqt) = -1._wp/(crtau_ts*tau_diss(i,kz))
    ! Diffusion coefficient for 'qt' is computed above
  END DO
END DO

DO i = i_start, i_end
  ! Neumann b.c. at the surface, vertical gradient (flux) of tt' is set to zero
  ! (Note that Dirichlet lower b.c. is not used since the surface fluxes
  ! are not necessarily known during the initialization.)
  lower(i,nqt) = 0._wp
  ! Dirichlet upper b.c., 'qt' is set to zero;
  ! this b.c. prevents accumulation of 'qt' near the level 'k_st'.
  upper(i,nqt) = 0._wp
END DO

!----------------------------------------------------------------------------------------------------------------
! Setup of diffusion equation for the total water content variance
!----------------------------------------------------------------------------------------------------------------

DO kz = k_st, ke
  DO i = i_start, i_end
    input_field(i,kz,nqq) = qq(i,kz)
    source  (i,kz,nqq) = -2._wp*w_q_t(i,kz)*grad_q_t(i,kz)
    lin_term(i,kz,nqq) = -1._wp/(crtau_ts*tau_diss(i,kz))
    ! Diffusion coefficient for 'qq' is computed above
  END DO
END DO

DO i = i_start, i_end
  ! Neumann b.c. at the surface, vertical gradient (flux) of tt' is set to zero
  ! (Note that Dirichlet lower b.c. is not used since the surface fluxes
  ! are not necessarily known during the initialization.)
  lower(i,nqq) = 0._wp
  ! Dirichlet upper b.c., 'qq' is set to its minimum value;
  ! this b.c. prevents accumulation of 'qq' near the level 'k_st'.
  upper(i,nqq) = small
END DO

!---------------------------------------------------------------------------------------------------
! Solve tridiagonal equation systems
!---------------------------------------------------------------------------------------------------

! In order to find a steady-state solution (the time-rate-of-change term is dropped out),
! the non-stationary flag 'fnonsta' must be set equal to 0, 'input_field' must be zero as well,
! and an arbirtrary time step 'dt' can be used (e.g., 'dt=1').

! Note that within 'tridiag' the tridiagonal systems is actually solved
! for the levels 'k_st+1' through 'ke'.
! In order to solve for the levels 'k_st' through 'ke', routines
! 'coef_tridiag' and 'tridiag' should be called with 'k_st=k_st-1'.
! Make sure that all required fields are defined at the level 'kz=k_st-1'.
! For specific cloud water content, 'k_st' is actually 'k_st_cld'.

! TKE
! Set coefficients of the tridiagonal equation system
CALL coef_tridiag(ie=ie, ke=ke, k_st=k_st-1, i_start=i_start, i_end=i_end,  &
 &                dt=dt, fnonsta=1._wp,                                     &
 &                hhl=hhl(:,:), coef=diff_tke(:,:),                         &
 &                field=input_field(:,:,ntke),                              &
 &                source=source(:,:,ntke), lin_term=lin_term(:,:,ntke),     &
 &                rho_fl=rho(:,:), rho_hl=rho_hl(:,:),                      &
 &                low_bc_type='Neumann', upp_bc_type='Dirichlet',           &
 &                low_bc=lower(:,ntke), upp_bc=upper(:,ntke),               &
 &                grid=1, impl=impl_tke,                                    &
 &                a=a(:,:), b=b(:,:), c=c(:,:), f=f(:,:))
! Solve tridiagonal equation system
CALL tridiag(ie, ke, k_st-1, i_start, i_end, a(:,:), b(:,:), c(:,:), f(:,:), output_field(:,:,ntke))

! Scalar (co)variances
DO nvar = ntt, nqq
  CALL coef_tridiag(ie=ie, ke=ke, k_st=k_st-1, i_start=i_start, i_end=i_end,  &
   &                dt=dt, fnonsta=1._wp,                                     &
   &                hhl=hhl(:,:), coef=diff_sv(:,:),                          &
   &                field=input_field(:,:,nvar),                              &
   &                source=source(:,:,nvar), lin_term=lin_term(:,:,nvar),     &
   &                rho_fl=rho(:,:), rho_hl=rho_hl(:,:),                      &
   &                low_bc_type='Neumann', upp_bc_type='Dirichlet',           &
   &                low_bc=lower(:,nvar), upp_bc=upper(:,nvar),               &
   &                grid=1, impl=impl_sv,                                     &
   &                a=a(:,:), b=b(:,:), c=c(:,:), f=f(:,:))
  CALL tridiag(ie, ke, k_st-1, i_start, i_end, a(:,:), b(:,:), c(:,:), f(:,:), output_field(:,:,nvar))
END DO

! Update and clip TKE and scalar (co)variances
DO kz = k_st, ke
  DO i = i_start, i_end
    tke(i,kz) = MIN(MAX(output_field(i,kz,ntke), tkemin_ts), tkemax_ini)
  END DO
END DO

END IF tke_sv_difeq

!---------------------------------------------------------------------------------------------------
! Set TKE and scalar (co)variances at the surface and above the level 'k_st'
!---------------------------------------------------------------------------------------------------

! Set the surface values of scalar (co)variances equal
! to their values at the first model level above the surface
! Note that 'tke(i,ke+1)' should not be set equal to 'tke(i,ke)'
! as 'tke(i,ke+1)' is determined within the surface-layer scheme.
! (In ICON, setting 'tke(i,ke+1)=tke(i,ke)' affects the model behaviour
! and may lead to model crash.)
DO i = i_start, i_end
  tt(i,ke+1) = tt(i,ke)
  qt(i,ke+1) = qt(i,ke)
  qq(i,ke+1) = qq(i,ke)
END DO

! Set TKE and scalar (co)variances above the level 'k_st' equal
! to their values at the level 'k_st'
DO kz = 1, k_st-1
  DO i = i_start, i_end
    tke(i,kz) = tke(i,k_st)
    tt(i,kz) = tt(i,k_st)
    qt(i,kz) = qt(i,k_st)
    qq(i,kz) = qq(i,k_st)
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! Smooth 'tke' and scalar-(co)variances to avoid jagged initial profiles
! [smooting is only applied to equilibrium profiles of TKE and scalara (co)variances;
!  array 'tau_diss' is used as a placeholder]
!---------------------------------------------------------------------------------------------------

smooth_ini: IF((l_smooth_ini) .AND. (i_iter <= niter_init_alg)) THEN

! 'tke'
DO kz = k_st, ke
  DO i = i_start, i_end
    tau_diss(i,kz) = 0.25_wp*tke(i,kz-1) + 0.5_wp*tke(i,kz) + 0.25_wp*tke(i,kz+1)
  END DO
END DO
DO kz = k_st, ke
  DO i = i_start, i_end
    tke(i,kz) = tau_diss(i,kz)
  END DO
END DO
! 'qt'
DO kz = k_st, ke
  DO i = i_start, i_end
    tau_diss(i,kz) = 0.25_wp*qt(i,kz-1) + 0.5_wp*qt(i,kz) + 0.25_wp*qt(i,kz+1)
  END DO
END DO
DO kz = k_st, ke
  DO i = i_start, i_end
    qt(i,kz) = tau_diss(i,kz)
  END DO
END DO
! 'tt'
DO kz = k_st, ke
  DO i = i_start, i_end
    tau_diss(i,kz) = 0.25_wp*tt(i,kz-1) + 0.5_wp*tt(i,kz) + 0.25_wp*tt(i,kz+1)
  END DO
END DO
DO kz = k_st, ke
  DO i = i_start, i_end
    tt(i,kz) = tau_diss(i,kz)
  END DO
END DO
! 'qq'
DO kz = k_st, ke
  DO i = i_start, i_end
    tau_diss(i,kz) = 0.25_wp*qq(i,kz-1) + 0.5_wp*qq(i,kz) + 0.25_wp*qq(i,kz+1)
  END DO
END DO
DO kz = k_st, ke
  DO i = i_start, i_end
    qq(i,kz) = tau_diss(i,kz)
  END DO
END DO

END IF smooth_ini

!---------------------------------------------------------------------------------------------------
! End iteration loop
!---------------------------------------------------------------------------------------------------

END DO iteration_loop

!---------------------------------------------------------------------------------------------------
! Eddy diffusivites for mean momentum and mean scalars for output (half levels)
!---------------------------------------------------------------------------------------------------

tkvm_tkvh_opt: IF(PRESENT(tkvh) .AND. PRESENT(tkvm)) THEN

! Quantities are at half levels
DO kz = k_st, ke
  DO i = i_start, i_end
    str_01 = length(i,kz)*SQRT(tke(i,kz))/c_eps_var(i,kz)
    tkvm(i,kz) = str_01*stab_mom(i,kz)
    tkvh(i,kz) = str_01*stab_sclr(i,kz)
  END DO
END DO

! Set diffusion coefficients above the level 'k_st' are equali to their valuas at 'k_st'
DO kz = 1, k_st-1
  DO i = i_start, i_end
    tkvm(i,kz) = tkvm(i,k_st)
    tkvh(i,kz) = tkvh(i,k_st)
  END DO
END DO

END IF tkvm_tkvh_opt

!---------------------------------------------------------------------------------------------------
! Standard deviation of linearized saturation deficit/excess (s-variable) at half levels for output
!---------------------------------------------------------------------------------------------------

rcld_opt: IF(PRESENT(rcld)) THEN

! 'rcld' is limited from below by a small value
DO kz = k_st, ke
  DO i = i_start, i_end
    rcld(i,kz) = (qq(i,kz)+P_th(i,kz)*P_th(i,kz)*tt(i,kz)-2._wp*P_th(i,kz)*qt(i,kz))/(Q_th(i,kz)*Q_th(i,kz))
    rcld(i,kz) = SQRT(MAX(rcld(i,kz),0._wp))
    rcld(i,kz) = MAX(rcld(i,kz),small)
  END DO
END DO

! 'rcld' at the surface is set equal to its value at the first model level above the surface
DO i = i_start, i_end
  rcld(i,ke+1) =rcld(i,ke)
END DO

! 'rcld' above the level 'k_st' is set to a small value
DO kz = 1, k_st-1
  DO i = i_start, i_end
    rcld(i,kz) = small
  END DO
END DO

END IF rcld_opt

!---------------------------------------------------------------------------------------------------
! Check initial profiles
!---------------------------------------------------------------------------------------------------

! Compute maximum values of SOMs
CheckIniProfiles: IF(l_dbg) THEN

kz_max_tke = 1
kz_max_tt = 1
kz_max_qq = 1
kz_max_qt = 1
tke_max = 0._wp
tt_max = 0._wp
qq_max = 0._wp
qt_maxmin = 0._wp

DO kz = 1, ke+1
  DO i = i_start, i_end
    ! tke
    IF(tke(i,kz) > tke_max) THEN
      kz_max_tke  = kz
      tke_max = tke(i,kz)
    END IF
    ! tt
    IF(tt(i,kz) > tt_max) THEN
      kz_max_tt  = kz
      tt_max = tt(i,kz)
    END IF
    ! qq
    IF(qq(i,kz) > qq_max) THEN
      kz_max_qq  = kz
      qq_max = qq(i,kz)
    END IF
    ! qt
    IF(ABS(qt(i,kz)) > ABS(qt_maxmin)) THEN
      kz_max_qt  = kz
      qt_maxmin = qt(i,kz)
    END IF
  END DO
END DO

! Save maximum TKE and other values
WRITE(*,20) kz_max_tke, tke_max, kz_max_tt, tt_max, kz_max_qq, qq_max, kz_max_qt, qt_maxmin
20 FORMAT('tkesv_init_END: kz_max_tke=', I3, '  TKE_max=', E12.5,  &
 &        '   kz_max_tt=', I3, '  TT_max=', E12.5,   &
 &        '   kz_max_qq=', I3, '  QQ_max=', E12.5,   &
 &        '   kz_max_qt=', I3, '  QT_maxmin=', E12.5)

! Stop model execution
WRITE(nameerr,*) "TKESV is initialized using init_light_turb_tkesv"
WRITE(texterr,*) "niter_init = 1"
CALL finish(TRIM(nameerr), TRIM(texterr))

END IF CheckIniProfiles

!---------------------------------------------------------------------------------------------------
! End calculations
!===================================================================================================

END SUBROUTINE init_light_turb_tkesv

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! The procedure computes stability functions of the light version of the TKESV scheme (TKESVlight).
!! Wihin the framework of TKESVlight, only "isotropic" shear production terms
!! are retained in the Reynolds-stress equation, whereas other mean-shear terms,
!! i.e., the products of the departure-from-isotropy tensor and the mean-velocity-gradient tensor
!! (its symmetric and anti-symmetric parts) are neglected.
!! Stability functions are regularized in the regime of growing turbulence,
!! where the actual TKE exceeds the equilibrium TKE of the level 2.p scheme
!! [equilibrium TKE, non-equilibrium scalar (co)variances].
!! The equilibrium TKE is computed iteratively, using a quadratic formulation
!! that closely approximates a solution of cubic equation
!! for the equilibrium TKE of the level 2.p scheme.
!!

SUBROUTINE stabfun_tkesv_light(ie, ke, k_st, i_start, i_end,         &
 &                             c_eps_var, tke, length, S2, bvf, Pt,  &
 &                             tke2, stab_mom, stab_sclr, stab_sclr_ng)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

! Procedure arguments

! Input arguments

INTEGER, INTENT(IN) :: &
 & ie                , & !< number of grid points in the horizontal direction
 & ke                , & !< index of the lowest full model level
 & k_st              , & !< index of vertical level above which turbulent mixing is ignored
 & i_start           , & !< start index of horizontal loop
 & i_end                 !< end index of horizontal loop

REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  c_eps_var                 , & !< "constant" in the dissipation term in the TKE equation
                                  !< (different values for stably and unstably stratified layers are used,
                                  !< or, alternatively, an interpolation between the two limiting values)
 &  tke                       , & !< TKE [ m^{2} s^{-2} ]
 &  length                    , & !< turbulence lengths scale [ m ]
 &  S2                        , & !< square of mean velocity shear [ s^{-2} ]
 &  bvf                       , & !< square of buoyancy frequency [ s^{-2} ]
 &  Pt                            !< square of turbulence potential energy [ m^{4} s^{-4} ]

! Output arguments

REAL(KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 &  tke2             , & !< TKE of the level 2.p scheme [ m^{2} s^{-2} ]
 &  stab_mom         , & !< stability function for momentum [-]
 &  stab_sclr        , & !< stability function for scalars, gradient part [-]
 &  stab_sclr_ng         !< stability function for scalars, non-gradient part [-]

!===================================================================================================

! Local variables

INTEGER :: &
 & ix    , &  !< horizontal loop index
 & kz    , &  !< vertical loop index
 & iiter      !< iteration index

REAL(KIND=wp) :: &
 & discr       , & !< discriminant of quatratic equation for the equilibrium TKE [ m^{4} s^{-4} ]
!_nu & tke2stbl    , & !< equilibrium TKE without sharp cut-off in stable stratification [ m^{2} s^{-2} ]
 & N2tau2      , & !< square of buoyancy frequency times square of turbulence time scale [-]
 & S2tau2      , & !< square of mean velocity shear times square of turbulence time scale [-]
 & T2tau2      , & !< dimensionless turbulence potential energy squared [-]
 & denom       , & !< denominator of stability functions [-]
 & tkemax      , & !< maximum of actual TKE and equilibrium TKE of the level 2.p scheme [ m^{2} s^{-2} ]
 & tkerat      , & !< square root of ratio of actual TKE and equilibrium TKE of the level 2.p scheme [-]
 & str_01      , & !< storage variable
 & str_02      , & !< storage variable
 & str_03      , & !< storage variable
 & str_04          !< storage variable

! Local arrays

REAL(KIND=wp), DIMENSION(ie,ke+1) :: &
 & l2S2       , & !< square of turbulence lengths scale times square of mean velocity shear [ m^{2} s^{-2} ]
 & l2N2           !< square of turbulence lengths scale times square of buoyancy frequency [ m^{2} s^{-2} ]

!===================================================================================================
! Start calculations
!---------------------------------------------------------------------------------------------------

! Second-order moments and stability functions are at half-levels

! Compute auxiliary quantities
DO kz = k_st, ke         ! Vertical loop
  DO ix = i_start, i_end   ! Horizontal loop
    str_01 = length(ix,kz)*length(ix,kz)
    l2S2(ix,kz) = str_01*S2(ix,kz)
    ! 'bvf' is negative in stable stratification
    l2N2(ix,kz) = -str_01*bvf(ix,kz)
  END DO  ! End of horizontal loop
END DO  ! End of vertical loop

! Compute equilibrium TKE of the level 2.p scheme
DO iiter = 1, niter_tke2  ! Iteration loop
  DO kz = k_st, ke          ! Vertical loop
    DO ix = i_start, i_end    ! Horizontal loop
      str_01 = c_eps_var(ix,kz)*c_eps_var(ix,kz)
      ! "Correction" term is zero during the first iteration
      S2tau2 = MERGE(l2S2(ix,kz)/(str_01*tke2(ix,kz)),  0.0_wp, (iiter > 1))
      N2tau2 = MERGE(l2N2(ix,kz)/(str_01*tke2(ix,kz)),  0.0_wp, (iiter > 1))
      ! Discriminant of the quadratic equation for the equilibrium TKE of the level 2.p scheme
      discr = (cu_lt*Ctt-cs1_lt*cs2_lt)*(cu_lt*Ctt-cs1_lt*cs2_lt)*l2S2(ix,kz)*l2S2(ix,kz)      &
       &    + ((1._wp/3._wp)*c1_lt+c2_lt)*((1._wp/3._wp)*c1_lt+c2_lt)*l2N2(ix,kz)*l2N2(ix,kz)  &
       &    - cl4S2N2_lt*l2S2(ix,kz)*l2N2(ix,kz)                                               &
       &    + 4._wp*cb_lt*str_01*Pt(ix,kz)*(1._wp+c1_lt*N2tau2+(c1_lt*Ctt*cs1_lt)*S2tau2)
      ! Equilibrium TKE
      tke2(ix,kz) = (0.5_wp/str_01)*((cu_lt*Ctt+cs1_lt*cs2_lt)*l2S2(ix,kz)    &
       &          - ((7._wp/3._wp)*c1_lt+c2_lt)*l2N2(ix,kz) + SQRT(MAX(discr,0.0_wp)))
      tke2(ix,kz) = MAX(tkemin_ts, tke2(ix,kz))
      ! Limit equilibrium TKE by an apprroximate solution of the equilibrium TKE equation
      ! to avoid sharp TKE cut-off in stable stratification
      ! (i.e., TKE approaches zero asymptotically as Ri increases)
!_nu      IF(l2N2(ix,kz) > 0.0_wp) THEN
!_nu        discr = 4._wp*(cu_lt*Ctt)*(cu_lt*Ctt)*l2S2(ix,kz)*l2S2(ix,kz)                            &
!_nu         &    + ((4._wp/3._wp)*c1_lt+c2_lt)*((4._wp/3._wp)*c1_lt+c2_lt)*l2N2(ix,kz)*l2N2(ix,kz)  &
!_nu         &    + 4._wp*cb_lt*str_01*Pt(ix,kz)*(1._wp+c1_lt*N2tau2+(c1_lt*Ctt*cs1_lt)*S2tau2)
!_nu        tke2stbl = (0.5_wp/str_01)*(-((4._wp/3._wp)*c1_lt+c2_lt)*l2N2(ix,kz) + SQRT(discr))
!_nu        tke2(ix,kz) = MAX(tke2stbl, tke2(ix,kz))
!_nu      END IF
    END DO  ! End of horizontal loop
  END DO  ! End of vertical loop
END DO  ! End of iteration loop

! Compute stability functions
DO kz = k_st, ke         ! Vertical loop
  DO ix = i_start, i_end   ! Horizontal loop
    ! Actual TKE vs. equilibrium TKE
    ! The use of 'tkemax' and 'tkerat' automatically switches between
    ! regularized ('tke < tke2') and non-regularized ('tke > tke2') stability functions
    tkemax = MAX(tke(ix,kz),tke2(ix,kz))
    tkerat = SQRT(MIN(tke(ix,kz)/tke2(ix,kz),1._wp))
    ! Auxiliary quantities
    str_01 = c_eps_var(ix,kz)*c_eps_var(ix,kz)
    S2tau2 = l2S2(ix,kz)/(str_01*tkemax)
    N2tau2 = l2N2(ix,kz)/(str_01*tkemax)
    T2tau2 = Pt(ix,kz)/(str_01*tkemax*tkemax)
    ! Denominator of stability functions
    str_02 = cs1_lt*cs2_lt*S2tau2
    str_03 = 1._wp+c1_lt*N2tau2
    denom = str_03*(1._wp+(4._wp*c1_lt/3._wp)*N2tau2) - str_02
    ! Momentum stability function
    stab_mom(ix,kz) = cu_lt*Ctt*(1._wp + c1_lt*((4._wp/3._wp)-(c2_lt*cs1_lt/cu_lt))*N2tau2  &
     &              - str_02 + (cb_lt*c1_lt*cs1_lt/cu_lt)*T2tau2)/denom
    stab_mom(ix,kz) = tkerat*stab_mom(ix,kz)
! Ad hoc tuning for ICON global may be used (c/o EM)
! Decrease momentum stability function in stable neutral stratification
!_nu    stab_mom(ix,kz) = stab_mom(ix,kz)*MERGE(tkerat*tkerat, tkerat, (l2N2(ix,kz) >= 0._wp))
    ! Scalar stability functions
    str_04 = 1._wp - str_02
    stab_sclr_ng(ix,kz) = cb_lt/str_04
    stab_sclr(ix,kz) = (c2_lt*str_03 + (cu_lt*cs2_lt)*S2tau2  &
     &               + stab_sclr_ng(ix,kz)*(c1_lt*str_02+(4._wp*c1_lt/3._wp)*str_03)*T2tau2)/denom
    stab_sclr_ng(ix,kz) = tkerat*stab_sclr_ng(ix,kz)
    stab_sclr(ix,kz) = tkerat*stab_sclr(ix,kz)
! No ad hoc tuning of non-gradient scalar stability function for ICON global (c/o EM)
! Ad hoc tuning for ICON global may be used (c/o EM)
! Increase gradient scalar stability function in unstable stratification
!_nu    stab_sclr(ix,kz) = MERGE(SQRT(SQRT(tkerat)), tkerat, (l2N2(ix,kz) < 0._wp))*stab_sclr(ix,kz)
  END DO  ! End of horizontal loop
END DO  ! End of vertical loop

!---------------------------------------------------------------------------------------------------
! End calculations
!===================================================================================================

END SUBROUTINE stabfun_tkesv_light

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Cubic equation of the form 'a*u^3 + b*u^2 + c*u + d = 0' is solved using Cardano's method.
!! Three roots are found, and a maximum positive root is chosen
!! which yields a physically meaningful value of the dimensionless quantity '(tau_eq*S)^(-2)',
!! where "tau_eq" is the TKE dissipation time scale based on the equlibrium value of the TKE,
!! and 'S' is the wind shear. Then, 'tau_eq' is used to determine the equilibrium TKE
!! that is required to compute regularized stability functions
!! in the formulations of the Reynolds stress and scalar fluxes.
!! Note that the coefficient 'a' in the cubic equation must be different from zero
!! ('a=1' is the recommended choice).
!!

ELEMENTAL FUNCTION cubic_equation(a, b, c, d)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

REAL (KIND=wp) :: cubic_equation

! Input arguments

REAL (KIND=wp), INTENT(IN) :: &
 &  a, b, c, d                  !< Coefficients of the cubic equation

!===================================================================================================

! Local parameters are defined in 'mo_data_tkesv'

! Local variables

REAL (KIND=wp) :: &
 & p_crdn       , & !< Coefficient of depressed cubic equation
 & q_crdn       , & !< Coefficient of depressed cubic equation
 & Q_discr      , & !< Discriminant
 & offset       , & !< = RootOfDepressedEq - RootOfOriginalEq
 & sqrt_Q       , & !< Square root of discriminant
 & alpha        , & !< Storage variable
 & beta         , & !< Storage variable
 & alpha3       , & !< Cube of alpha
 & beta3        , & !< Cube of beta
 & cos_arg      , & !< Argument of COS function (case of three real roots)
 & fctr             !< Factor (case of three real roots)

! Local arrays

REAL (KIND=wp) :: &
 & u(3)             !< Roots of cubic equations

!---------------------------------------------------------------------------------------------------
! End of header
!---------------------------------------------------------------------------------------------------

!===================================================================================================
! Start calculations
!---------------------------------------------------------------------------------------------------

! Coefficients of depressed cubic equation
p_crdn = (3._wp*a*c - b*b)/(3._wp*a*a)
q_crdn = (2._wp*b*b*b - 9._wp*a*b*c + 27._wp*a*a*d)/(27._wp*a*a*a)
! Discriminant
Q_discr = (p_crdn*cn1o3)**3 + (q_crdn*0.5_wp)**2
! Offset
offset = b/(3._wp*a)

! Compute roots of cubic equation as dependent on the Q_discr and p_crdn
IF(Q_discr > csmall_ce) THEN

  ! Discriminant is positive, there is one real root
  sqrt_Q = SQRT(Q_discr)
  alpha3 = -0.5_wp*q_crdn + sqrt_Q
  beta3  = -0.5_wp*q_crdn - sqrt_Q
  alpha  = SIGN(ABS(alpha3)**cn1o3, alpha3)
  beta   = SIGN(ABS(beta3)**cn1o3, beta3)
  u(1) = alpha + beta - offset
  ! Complex roots are not computed, negative values are used
  u(2) = -1._wp
  u(3) = u(2)

ELSE IF(Q_discr < -csmall_ce) THEN

  ! Discriminant is negative (coefficient p in depressed equation is also negative),
  ! there are three real roots
  fctr    = SQRT(-4._wp*cn1o3*p_crdn)
  cos_arg = cn1o3*ACOS(-0.5_wp*q_crdn*SQRT(-27._wp/(p_crdn*p_crdn*p_crdn)))
  u(1) = fctr*COS(cos_arg) - offset
  u(2) = -fctr*COS(cos_arg+pi_o_3) - offset
  u(3) = -fctr*COS(cos_arg-pi_o_3) - offset

ELSE IF(ABS(p_crdn) > csmall_ce) THEN

  ! Discriminant is zero, and coefficient p in depressed equation is non-zero
  ! There are three real roots, two of which are equal
  u(3) = 3._wp*q_crdn/p_crdn
  u(2) = -0.5_wp*u(3) - offset
  u(1) = u(3) - offset
  u(3) = u(2)

ELSE IF(ABS(p_crdn) <= csmall_ce) THEN

  ! Discriminant is zero and coefficient p is also zero,
  ! there are three equal real roots
  u(1) = -offset
  u(2) = u(1)
  u(3) = u(1)

ELSE

  ! No solution at all is found, set all three roots to a negative value
  u(1) = -1._wp
  u(2) = u(1)
  u(3) = u(1)

END IF

! Chose a maximum positive root
cubic_equation = MAXVAL(u, MASK=(u > 0._wp))

! If no positive root is found (MAXVAL returns a negative number of the largest magnitude),
! set the result to a negative value
cubic_equation = MERGE(-1.0_wp, cubic_equation, (cubic_equation < -csmall_ce))

!---------------------------------------------------------------------------------------------------
! End calculations
!===================================================================================================

END FUNCTION cubic_equation

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Linear tridiagonal equation system is solved by the sweep method.
!!

SUBROUTINE tridiag(ie, ke, k_st, i_start, i_end, a, b, c, f, y)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

! Procedure arguments

! Input arguments

INTEGER, INTENT(IN) :: &
 & ie                , & !< number of grid points in the horizontal direction
 & ke                , & !< index of the lowest full model level
 & k_st              , & !< index of vertical level above which turbulent mixing is ignored
 & i_start           , & !< start index of horizontal loop
 & i_end                 !< end index of horizontal loop

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 & a                                        , & !< sweep coefficient
 & b                                        , & !< sweep coefficient
 & c                                        , & !< sweep coefficient
 & f                                            !< sweep coefficient

! Output arguments

REAL (KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 & y                                             !< solution of linear system

!===================================================================================================

! Local variables

INTEGER :: &
 & i     , & !< horizontal loop index
 & m         !< vertical loop index

REAL (KIND=wp) :: &
 & rr               !< storage variable

! Local arrays

REAL (KIND=wp), DIMENSION(ie,ke) :: &
 & alpha                          , & !< storage array
 & beta                               !< storage array

!---------------------------------------------------------------------------------------------------
! End of header
!---------------------------------------------------------------------------------------------------

!===================================================================================================
! Start calculations
!---------------------------------------------------------------------------------------------------

m = k_st+1

DO i = i_start, i_end
  alpha(i,m) = b(i,m)/c(i,m)
  beta(i,m) = f(i,m)/c(i,m)
END DO

DO m = k_st+2, ke-1
  DO i = i_start, i_end
    rr = 1._wp/(c(i,m)-a(i,m)*alpha(i,m-1))
    alpha(i,m) = b(i,m)*rr
    beta(i,m) = (f(i,m)+a(i,m)*beta(i,m-1))*rr
  END DO
END DO

m = ke
DO i = i_start, i_end
  alpha(i,m) = 0._wp
  beta(i,m) = (f(i,m)+a(i,m)*beta(i,m-1))/(c(i,m)-a(i,m)*alpha(i,m-1))
  y(i,m) = beta(i,m)
END DO

DO m = ke-1, k_st+1, -1
  DO i = i_start, i_end
    y(i,m) = alpha(i,m)*y(i,m+1)+beta(i,m)
  END DO
END DO

!---------------------------------------------------------------------------------------------------
! End calculations
!===================================================================================================

END SUBROUTINE tridiag

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Coefficients of the tridiagonal equation system are specified.
!! Note the density ratios 'dr_pp' and 'dr_qq'.
!! These quantities enter the expressions for diffusion coefficients and
!! for the boundary conditions to account for the fact
!! that the scheme is formulated in terms of mass-weighted quantities
!! (Hesselberg averaging vs. Reynolds averaging).
!!

SUBROUTINE coef_tridiag(ie, ke, k_st, i_start, i_end, dt, fnonsta,  &
 &                      hhl, coef, field, source, lin_term,         &
 &                      rho_fl, rho_hl,                             &
 &                      low_bc_type, upp_bc_type, low_bc, upp_bc,   &
 &                      grid, impl, a, b, c, f, tvm)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

! Procedure arguments

! Input arguments

INTEGER, INTENT(IN) :: &
 & ie                , &  !< number of grid points in the horizontal direction
 & ke                , &  !< index of the lowest full model level
 & k_st              , &  !< index of vertical level above which turbulent mixing is ignored
 & i_start           , &  !< start index of horizontal loop
 & i_end                  !< end index of horizontal loop

REAL (KIND=wp), INTENT(IN) :: &
 & dt         , & !< time step [ s ]
 & fnonsta        !< non-stationary flag [ - ]
                  !< (1 in non-steady equation is solved, 0 if the time-rate-of-change term is dropped out)
                  !< Note that 'field=0' and 'dt' is arbitrary (e.g., 'dt=1') is steady equation is solved.

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 & hhl          !< height of model half levels [ m ]

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 & coef       , &  !< diffusion coefficient                              [ m^{2} s^{-1} ]
 & field      , &  !< variable being considered at the current time step [ ]
 & source     , &  !< respective source term                             [ ]
 & lin_term        !< respective coefficient of linear term              [ ]

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 & rho_fl          !< air density at full levels [ Kg m^{-3} ]

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 & rho_hl          !< air density at half levels [ Kg m^{-3} ]

CHARACTER (len=*), INTENT(IN) :: &
 & low_bc_type   , &  !< type of lower boundary condition (Dirichlet or Neumann)
 & upp_bc_type        !< type of upper boundary condition (Dirichlet or Neumann)

REAL (KIND=wp), DIMENSION(:), INTENT(IN) :: &
 & low_bc     , &  !< lower boundary condition [ ]
 & upp_bc          !< upper boundary condition [ ]

INTEGER, INTENT(IN) :: &
 & grid             !< type of vertical grid (1 - half levels, 2 - full levels)

REAL (KIND=wp), INTENT(IN) :: &
 & impl             !< implicitness factor (0 - explicit, 1 - implicit)

! Optional input arguments

REAL (KIND=wp), DIMENSION(:), OPTIONAL, INTENT(IN) :: &
 & tvm          !< turbulent-transfer velocity scales for momentum at the surface [ m s^{-1} ]

! Output arguments

REAL (KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 & a                                             , & !< sweep coefficient
 & b                                             , & !< sweep coefficient
 & c                                             , & !< sweep coefficient
 & f                                                 !< sweep coefficient

!===================================================================================================

! Local variables

INTEGER :: &
 & i     , &  !< horizontal loop index
 & m     , &  !< vertical loop index
 & m_coef, &  !< index for diffusion coefficiets
 & m_anf , &  !< start index (uppermost level)
 & m_end      !< end index (lowermost level)

REAL (KIND=wp) :: &
 & dz_2         , &  !< storage variable
 & dz_for       , &  !< storage variable
 & dz_back      , &  !< storage variable
 & pp           , &  !< storage variable
 & qq           , &  !< storage variable
 & dr_pp        , &  !< storage variable (density ratio)
 & dr_qq        , &  !< storage variable (density ratio)
 & omimpl            !< derived constand

! Local arrays

REAL (KIND=wp), DIMENSION(ie,ke) :: &
 & p                              , &  !< storage array
 & q                                   !< storage array

!---------------------------------------------------------------------------------------------------
! End of header
!---------------------------------------------------------------------------------------------------

!===================================================================================================
! Start calculations
!---------------------------------------------------------------------------------------------------

! Derived constant (one minus implicitness factor)
omimpl = 1._wp-impl

! Indices of uppermost and lowermost levels
m_anf = k_st+1
m_end = ke

! Auxiliary quantities
DO m = k_st+1, ke-1
  DO i = i_start, i_end
    dz_2 = MERGE((hhl(i,m-1)-hhl(i,m+1))*0.5_wp, hhl(i,m)-hhl(i,m+1), (grid == 1))
    dz_for = MERGE(hhl(i,m)-hhl(i,m+1),(hhl(i,m)-hhl(i,m+2))*0.5_wp, (grid == 1))
    dz_back = MERGE(hhl(i,m-1)-hhl(i,m),(hhl(i,m-1)-hhl(i,m+1))*0.5_wp, (grid == 1))
    p(i,m) = dt/(dz_back*dz_2)
    q(i,m) = dt/(dz_for*dz_2)
  END DO
END DO

! Auxiliary quantities at the lowermost level
m = m_end
DO i = i_start, i_end
  dz_back = MERGE(hhl(i,m-1)-hhl(i,m),(hhl(i,m-1)-hhl(i,m+1))*0.5_wp, (grid == 1))
  IF(grid == 1) THEN
    dz_for = hhl(i,m)-hhl(i,m+1)
    dz_2   = (hhl(i,m-1)-hhl(i,m+1))*0.5_wp
  ELSE
    ! Only needed for grid 2 and Dirichlet lower b.c.
    dz_for = (hhl(i,m)-hhl(i,m+1))*0.5_wp
    dz_2   = hhl(i,m)-hhl(i,m+1)
  END IF
  p(i,m)  = dt/(dz_back*dz_2)
  q(i,m)  = dt/(dz_for*dz_2)
END DO

! Uppermost level
m = m_anf
m_coef = MERGE(m, m+1, (grid == 1))
IF(upp_bc_type == 'Neumann') THEN
  DO i = i_start, i_end
    dz_2 = MERGE((hhl(i,m-1)-hhl(i,m+1))*0.5_wp, hhl(i,m)-hhl(i,m+1), (grid == 1))
    ! Density ratios
    dr_pp = MERGE(rho_fl(i,m_coef-1)/rho_hl(i,m), rho_hl(i,m_coef-1)/rho_fl(i,m), (grid == 1))
    dr_qq = MERGE(rho_fl(i,m_coef)/rho_hl(i,m), rho_hl(i,m_coef)/rho_fl(i,m), (grid == 1))
    qq = dr_qq*q(i,m)*coef(i,m_coef)
    a(i,m) = 0._wp
    b(i,m) = qq*impl
    c(i,m) = fnonsta + impl*(qq-lin_term(i,m)*dt)
    ! Note that 'upp_bc' is multiplied by the density ratio
    f(i,m) = field(i,m) + source(i,m)*dt - dr_pp*upp_bc(i)*dt/dz_2  &
     &     + omimpl*(field(i,m+1)*qq+field(i,m)*(lin_term(i,m)*dt-qq))
  END DO
ELSE
  ! (upp_bc_type == 'Dirichlet')
  DO i = i_start, i_end
    ! Density ratios
    dr_pp = MERGE(rho_fl(i,m_coef-1)/rho_hl(i,m), rho_hl(i,m_coef-1)/rho_fl(i,m), (grid == 1))
    dr_qq = MERGE(rho_fl(i,m_coef)/rho_hl(i,m), rho_hl(i,m_coef)/rho_fl(i,m), (grid == 1))
    pp = dr_pp*p(i,m)*coef(i,m_coef-1)
    qq = dr_qq*q(i,m)*coef(i,m_coef)
    a(i,m) = 0._wp
    b(i,m) = qq*impl
    c(i,m) = fnonsta +impl*(pp+qq-lin_term(i,m)*dt)
    f(i,m) = field(i,m) + source(i,m)*dt + upp_bc(i)*pp  &
     &     + omimpl*(field(i,m+1)*qq+field(i,m)*(lin_term(i,m)*dt-pp-qq))
  END DO
END IF

! All levels apart from the uppermost and lowermost levels
DO m = m_anf+1, m_end-1
  m_coef = MERGE(m, m+1, (grid == 1))
  DO i = i_start, i_end
    ! Density ratios
    dr_pp = MERGE(rho_fl(i,m_coef-1)/rho_hl(i,m), rho_hl(i,m_coef-1)/rho_fl(i,m), (grid == 1))
    dr_qq = MERGE(rho_fl(i,m_coef)/rho_hl(i,m), rho_hl(i,m_coef)/rho_fl(i,m), (grid == 1))
    pp = dr_pp*p(i,m)*coef(i,m_coef-1)
    qq = dr_qq*q(i,m)*coef(i,m_coef)
    a(i,m) = pp*impl
    b(i,m) = qq*impl
    c(i,m) = fnonsta + impl*(pp+qq-lin_term(i,m)*dt)
    f(i,m) = field(i,m) + source(i,m)*dt  &
    &      + omimpl*(field(i,m-1)*pp+field(i,m+1)*qq+field(i,m)*(lin_term(i,m)*dt-pp-qq))
  END DO
END DO

! Lowermost level
m = m_end
m_coef = MERGE(m, m+1, (grid == 1))
IF(low_bc_type == 'Neumann') THEN
  DO i = i_start, i_end
    dz_2 = MERGE((hhl(i,m-1)-hhl(i,m+1))*0.5_wp, hhl(i,m)-hhl(i,m+1), (grid == 1))
    ! Density ratios
    dr_pp = MERGE(rho_fl(i,m_coef-1)/rho_hl(i,m), rho_hl(i,m_coef-1)/rho_fl(i,m), (grid == 1))
    dr_qq = MERGE(rho_fl(i,m_coef)/rho_hl(i,m), rho_hl(i,m_coef)/rho_fl(i,m), (grid == 1))
    pp = dr_pp*p(i,m)*coef(i,m_coef-1)
    b(i,m) = 0._wp
    a(i,m) = pp*impl
    c(i,m) = fnonsta + impl*(pp-lin_term(i,m)*dt)
    ! Note that 'low_bc' is multiplied by the density ratio
    f(i,m) = field(i,m) + source(i,m)*dt + dr_qq*low_bc(i)*dt/dz_2  &
     &     + omimpl*(field(i,m-1)*pp + field(i,m)*(lin_term(i,m)*dt-pp))
  END DO
ELSE
  ! (low_bc_type == 'Dirichlet')
  IF(grid == 2) THEN
    ! Dirichlet b.c. is used for mean wind (full-level quantity) at the surface
    ! (this option is not yet available for mean scalar quantities)
    DO i = i_start, i_end
      dz_2 = hhl(i,m)-hhl(i,m+1)
      ! Density ratios
      dr_pp = rho_hl(i,m_coef-1)/rho_fl(i,m)
      dr_qq = rho_hl(i,m_coef)/rho_fl(i,m)
      pp = dr_pp*p(i,m)*coef(i,m_coef-1)
      qq = dr_qq*q(i,m)*coef(i,m_coef)
      b(i,m) = 0._wp
      a(i,m) = pp*impl
      c(i,m) = fnonsta - impl*dt*lin_term(i,m) + impl*pp + impl*dr_qq*dt*tvm(i)/dz_2
      f(i,m) = field(i,m) + dt*source(i,m) + dr_qq*dt*tvm(i)*low_bc(i)/dz_2  &
       &     - omimpl*dr_qq*dt*tvm(i)*field(i,m)/dz_2                        &
       &     + omimpl*(pp*field(i,m-1)+field(i,m)*(dt*lin_term(i,m)-pp))
    END DO
  ELSE
    ! Dirichlet b.c. is used for half-level quantities at the surface
    DO i = i_start, i_end
      ! Density ratios
      dr_pp = rho_fl(i,m_coef-1)/rho_hl(i,m)
      dr_qq = rho_fl(i,m_coef)/rho_hl(i,m)
      pp = dr_pp*p(i,m)*coef(i,m_coef-1)
      qq = dr_qq*q(i,m)*coef(i,m_coef)
      b(i,m) = 0._wp
      a(i,m) = pp*impl
      c(i,m) = fnonsta +impl*(pp+qq-lin_term(i,m)*dt)
      f(i,m) = field(i,m) + source(i,m)*dt + low_bc(i)*qq  &
       &     + omimpl*(field(i,m-1)*pp+field(i,m)*(lin_term(i,m)*dt-pp-qq))
    END DO
  END IF
END IF

!---------------------------------------------------------------------------------------------------
! End calculations
!===================================================================================================

END SUBROUTINE coef_tridiag

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Fractional cloud cover and the amount of cloud condensate are computed
!! using a statistical cloud scheme proposed by Bechtold et al. (1995).
!! The scheme is based on an assumed-PDF quasi-Gaussian fomulation
!! with an exponential tail at (strong) grid-scale undersaturation.
!!
!! Bechtold, P., J. W. M. Cuijpers, P. Mascart, and P. Trouilhet, 1995:
!! Modeling of trade wind cumuli with a low-order turbulence model:
!! Toward a unified description of Cu and Sc clouds in meteorological models.
!! J. Atmos. Sci, 52, 455-463.
!! doi: https://doi.org/10.1175/1520-0469(1995)052<0455:MOTWCW>2.0.CO;2
!!

SUBROUTINE sgscld_b95(k_st_cld, ke, i_start, i_end,  & !< In
 &                    svar, rcld, q_t,               & !< In
 &                    cld, q_l_sgs)                    !< Out

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

! Procedure arguments

! Input arguments

INTEGER, INTENT(IN) :: &
 &  k_st_cld         , & !< index of the level above which clouds are not considered
 &  ke               , & !< index of the lowest full model level
 &  i_start          , & !< start index of horizontal loop
 &  i_end                !< end index of horizontal loop

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  svar                                    , & !< linearized saturation deficit/excess (s-variable) [ Kg Kg^{-1} ] [-]
 &  q_t                                         !< total water specific humidity [-]

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  rcld                                        !< standard deviation of s-variable [-]

! Output arguments

REAL (KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 &  cld                                      , & !< fractional cloud cover [-]
 &  q_l_sgs                                      !< amount of cloud condensate (specific liquid water content) [-]

!===================================================================================================

! Local variables

INTEGER :: &
 &  i    , & !< horizontal loop index
 &  kz       !< vertical loop index

REAL (KIND=wp) :: &
 &  q1          , & !< normalized standard deviation of linearized saturation deficit/excess [-]
 &  cld_gauss   , & !< fractional cloud cover computed with quasi-Gaussian formulation [-]
 &  cld_exp     , & !< fractional cloud cover computed with exponential-tail formulation [-]
 &  q_l_gauss   , & !< specific liquid water content computed with quasi-Gaussian formulation [-]
 &  q_l_exp         !< specific liquid water content computed with exponential-tail formulation [-]

!---------------------------------------------------------------------------------------------------
! End of header
!---------------------------------------------------------------------------------------------------

!===================================================================================================
! Start calculations
!---------------------------------------------------------------------------------------------------

DO kz = k_st_cld, ke   ! Vertical loop
DO i = i_start, i_end  ! Horizontal loop

  IF(rcld(i,kz) <= small) THEN
    ! 'rcld' is small, the "0/1" cloud scheme is used.

    cld(i,kz) = ABS((SIGN(1.0_wp,svar(i,kz))+1.0_wp)*0.5_wp)
    q_l_sgs(i,kz) = cld(i,kz)*svar(i,kz)

  ELSE
    ! 'rcld' is sufficiently large, a full-fledged statistical cloud scheme is used.

    q1 = svar(i,kz)/rcld(i,kz)
    IF(q1 > 0._wp) THEN
      ! Grid-scale oversaturation, quasi-Gaussian formulation is used.
      cld(i,kz) = MIN(1.0_wp, MAX(0.0_wp, clc_diag*(1.0_wp+q1/q_crit)))
      q_l_sgs(i,kz) = MERGE(svar(i,kz), rcld(i,kz)*(q1+q_crit)*(q1+q_max)/(2._wp*(q_crit+q_max)),  &
       &              (q1 >= q_max))
    ELSE IF(q1 > q_crit_exp) THEN
      ! Weak undersaturation,
      ! interpolation between quasi-Gaussian and exponential-tail formulations is used.
      cld_gauss = MIN(1.0_wp, MAX(0.0_wp, clc_diag*(1.0_wp+q1/q_crit)))
      q_l_gauss = MERGE(0.0_wp, rcld(i,kz)*(q1+q_crit)*(q1+q_max)/(2._wp*(q_crit+q_max)),  &
       &          (q1 <= -q_crit))
      cld_exp = exp(q1-1._wp)
      q_l_exp = cld_exp*rcld(i,kz)
      cld(i,kz) = (-q1*cld_exp+(q1-q_crit_exp)*cld_gauss)/(-q_crit_exp)
      q_l_sgs(i,kz) = (-q1*q_l_exp+(q1-q_crit_exp)*q_l_gauss)/(-q_crit_exp)
     ELSE
       ! Strong undersaturation, exponential-tail formulation is used.
       cld(i,kz) = exp(q1-1._wp)
       q_l_sgs(i,kz) = cld(i,kz)*rcld(i,kz)
     END IF

  END IF

  ! Clipping cloud fraction and cloud condensate
  q_l_sgs(i,kz) = MIN(q_l_sgs(i,kz), q_t(i,kz))
  IF((cld(i,kz) < small) .OR. (q_l_sgs(i,kz) < small)) THEN
    cld(i,kz) = 0._wp
    q_l_sgs(i,kz) = 0._wp
  END IF

END DO  ! End of horizontal loop
END DO  ! End of vertical loop

!---------------------------------------------------------------------------------------------------
! End calculations
!===================================================================================================

END SUBROUTINE sgscld_b95

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Fractional cloud cover and the amount of cloud condensate are computed
!! using a statistical cloud scheme proposd by Naumann et al. (2013).
!! The scheme is based on an assumed-PDF three-parameter double-Gaussian fomulation.
!! The scheme requires the skewness of s-variable as an input.
!!
!! Naumann, A. K., A. Seifert, and J. P. Mellado, 2013:
!! A refined statistical cloud closure using double-Gaussian probability density functions.
!! Geosci. Model Dev., 6, 1641-1657.
!! doi: https://doi.org/10.1175/1520-0469(1995)052<0455:MOTWCW>2.0.CO;2
!!

SUBROUTINE sgscld_dblgauss(k_st_cld, ke, i_start, i_end,  & !< In
 &                         svar, rcld, sk_s, q_t,         & !< In
 &                         cld, q_l_sgs)                    !< Out

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

! Procedure arguments

! Input arguments

INTEGER, INTENT(IN) :: &
 &  k_st_cld         , & !< index of the level above which clouds are not considered
 &  ke               , & !< index of the lowest full model level
 &  i_start          , & !< start index of horizontal loop
 &  i_end                !< end index of horizontal loop

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  svar                                    , & !< linearized saturation deficit/excess (s-variable) [ Kg Kg^{-1} ] [-]
 &  sk_s                                    , & !< skewness of s-variable [-]
 &  q_t                                         !< total water specific humidity [-]

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  rcld                                        !< standard deviation of s-variable [-]

! Output arguments

REAL (KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 &  cld                                      , & !< fractional cloud cover [-]
 &  q_l_sgs                                      !< amount of cloud condensate (specific liquid water content) [-]

!===================================================================================================

! Local variables

INTEGER :: &
 &  i    , & !< horizontal loop index
 &  kz       !< vertical loop index

REAL (KIND=wp) :: &
 &  a_cld       , & !< parameter "a" in double-Gaussian formulation [-]
 &  sig1        , & !< standard deviation of "s" in the first Gaussian [-]
 &  sig2        , & !< standard deviation of "s" in the second Gaussian [-]
 &  s1          , & !< parameter "s" in the first Gaussian [-]
 &  s3              !< parameter "s" in the second Gaussian [-]

REAL (KIND=wp) :: &
 &  str_01, str_02  !< storage variables

!---------------------------------------------------------------------------------------------------
! End of header
!---------------------------------------------------------------------------------------------------

!===================================================================================================
! Start calculations
!---------------------------------------------------------------------------------------------------

DO kz = k_st_cld, ke   ! Vertical loop
DO i = i_start, i_end  ! Horizontal loop

  IF(rcld(i,kz) <= small) THEN
    ! 'rcld' is small, a "0/1" cloud scheme is used.

    cld(i,kz) = ABS((SIGN(1.0_wp,svar(i,kz))+1.0_wp)*0.5_wp)
    q_l_sgs(i,kz) = cld(i,kz)*svar(i,kz)

  ELSE
    ! 'rcld' is sufficiently large, a full-fledged statistical cloud scheme is used.

    ! Parameter 'a_cld' (relative weight of the first Gaussian)
    ! is computed using a power-law interpolation between exact asymptotic solutions.
    IF(sk_s(i,kz) > small) THEN
      a_cld = c_pinf*c_p0*sk_s(i,kz)/((c_p0**pow1*sk_s(i,kz)**(3._wp*pow1)+c_pinf**pow1)**(1.0_wp/pow1))
    ELSE IF(sk_s(i,kz) < -small) THEN
      a_cld = 1._wp+c_minf*c_m0*sk_s(i,kz)/((c_m0**pow2*ABS(sk_s(i,kz))**(3._wp*pow2)+c_minf**pow2)**(1.0_wp/pow2))
    ELSE
      a_cld = 0.5_wp
    END IF
    ! Standard deviations of the two Gaussians
    str_01 = sk_s(i,kz)/SQRT(alpha_cld+sk_s(i,kz)*sk_s(i,kz))
    IF(sk_s(i,kz) > 0._wp) THEN
      sig1 = rcld(i,kz)*(1._wp+gamma1*sk_s(i,kz)/SQRT(alpha_cld))
      sig2 = rcld(i,kz)*(1._wp-gamma2*str_01)
    ELSE
      sig1 = rcld(i,kz)*(1._wp+gamma3*str_01)
      sig2 = rcld(i,kz)*(1._wp-gamma3*str_01)
    END IF
    ! Parameters of the two Gaussians
    str_01 = sig1*sig1/(rcld(i,kz)*rcld(i,kz))
    str_02 = sig2*sig2/(rcld(i,kz)*rcld(i,kz))
    s1 = rcld(i,kz)*(SQRT(MAX((1._wp-a_cld)/a_cld*(1._wp-a_cld*str_01  &
     &   -(1._wp-a_cld)*str_02), 0._wp))) + svar(i,kz)
    s3 = rcld(i,kz)*(SQRT(MAX(a_cld/(1._wp-a_cld)*(1._wp-a_cld*str_01  &
     &   -(1._wp-a_cld)*str_02), 0._wp))) + svar(i,kz)
    ! Cloud fraction and cloud condensate
    str_01 = 0.5_wp*a_cld*(1._wp+ERF(s1/(sig1*sqrt2)))
    str_02 = 0.5_wp*(1._wp-a_cld)*(1._wp+ERF(s3/(sig2*sqrt2)))
    cld    (i,kz) = str_01 + str_02
    q_l_sgs(i,kz) = s1*str_01 + s3*str_02                             &
     &            + a_cld/sqrt2pi*sig1*EXP(-s1*s1/(2._wp*sig1*sig1))  &
     &            + (1._wp-a_cld)/sqrt2pi*sig2*EXP(-s3*s3/(2._wp*sig2*sig2))

  END IF

  ! Clipping cloud fraction and cloud condensate
  q_l_sgs(i,kz) = MIN(q_l_sgs(i,kz), q_t(i,kz))
  IF((cld(i,kz) < small) .OR. (q_l_sgs(i,kz) < small)) THEN
    cld(i,kz) = 0._wp
    q_l_sgs(i,kz) = 0._wp
  END IF

END DO  ! End of horizontal loop
END DO  ! End of vertical loop

!---------------------------------------------------------------------------------------------------
! End calculations
!===================================================================================================

END SUBROUTINE sgscld_dblgauss

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Fractional cloud cover and the amount of cloud condensate are computed
!! using a statistical cloud scheme
!! similar to the scheme proposed by Sommeria and Deardorff (1977).
!! The scheme is based on an assumed-PDF quasi-Gaussian fomulation.
!!

SUBROUTINE sgscld_gauss(k_st_cld, ke, i_start, i_end,  & !< In
 &                      svar, rcld, q_t,               & !< In
 &                      cld, q_l_sgs)                    !< Out

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

! Procedure arguments

! Input arguments

INTEGER, INTENT(IN) :: &
 &  k_st_cld         , & !< index of the level above which clouds are not considered
 &  ke               , & !< index of the lowest full model level
 &  i_start          , & !< start index of horizontal loop
 &  i_end                !< end index of horizontal loop

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  svar                                    , & !< linearized saturation deficit/excess (s-variable) [ Kg Kg^{-1} ] [-]
 &  q_t                                         !< total water specific humidity [-]

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  rcld                                        !< standard deviation of s-variable [-]

! Output arguments

REAL (KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 &  cld                                      , & !< fractional cloud cover [-]
 &  q_l_sgs                                      !< amount of cloud condensate (specific liquid water content) [-]

!===================================================================================================

! Local variables

INTEGER :: &
 &  i    , & !< horizontal loop index
 &  kz       !< vertical loop index

REAL (KIND=wp) :: &
 &  q1              !< normalized standard deviation of linearized saturation deficit/excess [-]

!---------------------------------------------------------------------------------------------------
! End of header
!---------------------------------------------------------------------------------------------------

!===================================================================================================
! Start calculations
!---------------------------------------------------------------------------------------------------

DO kz = k_st_cld, ke   ! Vertical loop
DO i = i_start, i_end  ! Horizontal loop

  IF(rcld(i,kz) <= small) THEN
    ! 'rcld' is small, the "0/1" cloud scheme is used.

    cld(i,kz) = ABS((SIGN(1.0_wp,svar(i,kz))+1.0_wp)*0.5_wp)
    q_l_sgs(i,kz) = cld(i,kz)*svar(i,kz)

  ELSE
    ! 'rcld' is sufficiently large, a full-fledged statistical cloud scheme is used.

    q1 = svar(i,kz)/rcld(i,kz)
    cld(i,kz) = MIN(1.0_wp, MAX(0.0_wp, clc_diag*(1.0_wp+q1/q_crit)))
    IF(q1 <= -q_crit) THEN
      q_l_sgs(i,kz) = 0.0_wp
    ELSE IF(q1 >= q_max) THEN
      q_l_sgs(i,kz) = svar(i,kz)
    ELSE
      q_l_sgs(i,kz) = rcld(i,kz)*(q1+q_crit)*(q1+q_max)/(2._wp*(q_crit+q_max))
    END IF

  END IF

  ! Clipping cloud fraction and cloud condensate
  q_l_sgs(i,kz) = MIN(q_l_sgs(i,kz), q_t(i,kz))
  IF((cld(i,kz) < small) .OR. (q_l_sgs(i,kz) < small)) THEN
    cld(i,kz) = 0._wp
    q_l_sgs(i,kz) = 0._wp
  END IF

END DO  ! End of horizontal loop
END DO  ! End of vertical loop

!---------------------------------------------------------------------------------------------------
! End calculations
!===================================================================================================

END SUBROUTINE sgscld_gauss

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Fractional cloud cover and the amount of cloud condensate are computed
!! using a statistical cloud scheme proposed by Cuijpers and Bechtold (1995).
!! The scheme is based on an assumed-PDF quasi-Gaussian fomulation
!! with an exponential tail at (strong) grid-scale undersaturation.
!!
!! Cuijpers, J. W. M., and P. Bechtold, P., 1995:
!! A simple parameterization of cloud water related variables for use in boundary layer models.
!! J. Atmos. Sci, 52, 2486-2490.
!! doi: https://doi.org/10.1175/1520-0469(1995)052<2486:ASPOCW>2.0.CO;2
!!

SUBROUTINE sgscld_cnb95(k_st_cld, ke, i_start, i_end,  & !< In
 &                      svar, rcld, q_t,               & !< In
 &                      cld, q_l_sgs)                    !< Out

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

! Procedure arguments

! Input arguments

INTEGER, INTENT(IN) :: &
 &  k_st_cld         , & !< index of the level above which clouds are not considered
 &  ke               , & !< index of the lowest full model level
 &  i_start          , & !< start index of horizontal loop
 &  i_end                !< end index of horizontal loop

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  svar                                    , & !< linearized saturation deficit/excess (s-variable) [ Kg Kg^{-1} ] [-]
 &  q_t                                         !< total water specific humidity [-]

REAL (KIND=wp), DIMENSION(:,:), INTENT(IN) :: &
 &  rcld                                        !< standard deviation of s-variable [-]

! Output arguments

REAL (KIND=wp), DIMENSION(:,:), INTENT(OUT) :: &
 &  cld                                      , & !< fractional cloud cover [-]
 &  q_l_sgs                                      !< amount of cloud condensate (specific liquid water content) [-]

!===================================================================================================

! Local variables

INTEGER :: &
 &  i    , & !< horizontal loop index
 &  kz       !< vertical loop index

REAL (KIND=wp) :: &
 &  q1              !< normalized standard deviation of linearized saturation deficit/excess [-]

!---------------------------------------------------------------------------------------------------
! End of header
!---------------------------------------------------------------------------------------------------

!===================================================================================================
! Start calculations
!---------------------------------------------------------------------------------------------------

DO kz = k_st_cld, ke   ! Vertical loop
DO i = i_start, i_end  ! Horizontal loop

  IF(rcld(i,kz) <= small) THEN
    ! 'rcld' is small, the "0/1" cloud scheme is used.

    cld(i,kz) = ABS((SIGN(1.0_wp,svar(i,kz))+1.0_wp)*0.5_wp)
    q_l_sgs(i,kz) = cld(i,kz)*svar(i,kz)

  ELSE
    ! 'rcld' is sufficiently large, a full-fledged statistical cloud scheme is used.

    q1 = svar(i,kz)/rcld(i,kz)
    cld(i,kz) = MIN(1.0_wp, MAX(0.0_wp, 0.5_wp+0.36_wp*ATAN(1.55_wp*q1)))
    q_l_sgs(i,kz) = MERGE((1._wp/2.71_wp+0.66_wp*q1+0.086_wp*q1*q1)*rcld(i,kz),  &
     &                    EXP(1.2_wp*q1-1._wp)*rcld(i,kz), (q1 >= 0._wp))

  END IF

  ! Clipping cloud fraction and cloud condensate
  q_l_sgs(i,kz) = MIN(q_l_sgs(i,kz), q_t(i,kz))
  IF((cld(i,kz) < small) .OR. (q_l_sgs(i,kz) < small)) THEN
    cld(i,kz) = 0._wp
    q_l_sgs(i,kz) = 0._wp
  END IF

END DO  ! End of horizontal loop
END DO  ! End of vertical loop

!---------------------------------------------------------------------------------------------------
! End calculations
!===================================================================================================

END SUBROUTINE sgscld_cnb95

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Numerator of the stability function used to compute Reynolds stress
!! within the framework of the TKESV level 3 scheme.
!!

ELEMENTAL FUNCTION Rstab3(x, y, z)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

REAL(KIND=wp) :: Rstab3

! Input arguments

REAL(KIND=wp), INTENT(IN) :: &
 &  x        , & !< stability function argument ('N2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)
 &  y        , & !< stability function argument ('S2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)
 &  z            !< stability function argument ('T2tau2') [ - ]
                 !< (turbulence potential energy made dimensionless with TKE)

!===================================================================================================

Rstab3 = -cn1o3*(-6._wp*Ctt*H1+6._wp*H1*Ct1*Ct2*y*Ctt+8._wp*H1*Fu*x        &
 &       +4._wp*C2*Fu*x+6._wp*Fu*C2*Ft*z*Ctt-8._wp*C1*Fu*x                 &
 &       -12._wp*Fu*C1*Ft*z*Ctt-6._wp*Fu*x*Ct1-9._wp*Fu*Ct1*Ft*z*Ctt)/Ctt

!===================================================================================================

END FUNCTION Rstab3

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Numerator of the stability function (down-gradient term)
!! used to compute scalar fluxes within the framework of the TKESV level 3 scheme.
!!

ELEMENTAL FUNCTION Pstab3a(x, y, z)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

REAL(KIND=wp) :: Pstab3a

REAL(KIND=wp), INTENT(IN) :: &
 &  x        , & !< stability function argument ('N2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)
 &  y        , & !< stability function argument ('S2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)
 &  z            !< stability function argument ('T2tau2') [ - ]
                 !< (turbulence potential energy made dimensionless with TKE)

!===================================================================================================

Pstab3a = y*y*Ct1*Ct2*(2._wp*Cu1/Ctt*(Ct2+2._wp*Cu3+Cu4)                 &
 &        -2._wp/Ctt*(Cu3*Cu4+Cu2*Cu4+4._wp*Cu2*Cu3))                    &
 &        +y*(-2._wp*Cu1/Ctt*(Cu4+2._wp*Cu3+Ct2)-2._wp*Ct1*Ct2*Fu/Ctt*x  &
 &        +2._wp/Ctt*(Ct1*Ct2+Cu3*Cu4+Cu2*Cu4+4._wp*Cu2*Cu3)             &
 &        +Ft*Fu/Ctt*(2._wp*Ct2*Cu3+4._wp*Cu3*Cu3-6._wp*Ct1*Cu3          &
 &        +8._wp*Cu2*Cu3-4._wp*Ct2*Cu2-3._wp*Ct1*Cu4+6._wp*Cu3*Cu4)*z    &
 &        -3._wp*Ft*Fu/Ctt*Ct1*Ct2*z)                                    &
 &        +(1._wp-Fu/Ctt*x)*(-2._wp/Ctt - 4._wp*Ft*Fu/Ctt*z)

!===================================================================================================

END FUNCTION Pstab3a

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Numerator of the stability function (non-gradient term)
!! used to compute scalar fluxes within the framework of the TKESV level 3 scheme.
!!

ELEMENTAL FUNCTION Pstab3b(x, y)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

REAL(KIND=wp) :: Pstab3b

! Input arguments

REAL(KIND=wp), INTENT(IN) :: &
 &  x        , & !< stability function argument ('N2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)
 &  y            !< stability function argument ('S2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)

!===================================================================================================

Pstab3b = y*y*(-3._wp*Ft*Ct1*Ct2*(Cu3*Cu4+Cu2*Cu4+4._wp*Cu2*Cu3))      &
 &        +y*(-Fu*Ft/Ctt*(2._wp*Ct2*Cu3+4._wp*Cu3*Cu3-6._wp*Ct1*Cu3    &
 &        +8._wp*Cu2*Cu3-4._wp*Ct2*Cu2-3._wp*Ct1*Cu4+6._wp*Cu3*Cu4)*x  &
 &        +3._wp*Ft*(Ct1*Ct2+Cu3*Cu4+Cu2*Cu4+4*Cu2*Cu3))               &
 &        -3._wp*Ft*(1._wp-Fu/Ctt*x)*(1._wp-cn4o3*Fu/Ctt*x)

!===================================================================================================

END FUNCTION Pstab3b

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Denominator of the Reynolds-stress stability function and
!! part of the denominator of the scalar-flux stability functions
!! used within the framework of the TKESV level 3 scheme.
!!

ELEMENTAL FUNCTION Qstab3(x, y)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

REAL(KIND=wp) :: Qstab3

! Input arguments

REAL(KIND=wp), INTENT(IN) :: &
 &  x        , & !< stability function argument ('N2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)
 &  y            !< stability function argument ('S2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)

!===================================================================================================

Qstab3 = y*y*(3._wp*Ct1*Ct2*(Cu3*Cu4+Cu2*Cu4+4._wp*Cu2*Cu3))        &
 &       +y*(x*Fu/Ctt*(2._wp*Ct2*Cu3+4._wp*Cu3*Cu3-6._wp*Ct1*Cu3    &
 &       +8._wp*Cu2*Cu3-4._wp*Ct2*Cu2-3._wp*Ct1*Cu4+6._wp*Cu3*Cu4)  &
 &       -3._wp*(Ct1*Ct2+Cu3*Cu4+Cu2*Cu4+4._wp*Cu2*Cu3))            &
 &       +3._wp*(1._wp-Fu/Ctt*x)*(1._wp-cn4o3*Fu/Ctt*x)

!===================================================================================================

END FUNCTION Qstab3

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Part of the denominator of the scalar-flux stability functions
!! used within the framework of the TKESV level 3 scheme.
!!

ELEMENTAL FUNCTION QQ3(y)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

REAL(KIND=wp) :: QQ3

! Input arguments

REAL(KIND=wp), INTENT(IN) :: &
 &  y            !< stability function argument ('S2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)

!===================================================================================================

QQ3 = -(1._wp - Ct1*Ct2*y)

!===================================================================================================

END FUNCTION QQ3

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Numerator of the stability function used to compute Reynolds stress
!! within the framework of a one-equation level 2.5 scheme.
!!

ELEMENTAL FUNCTION Rstab2_5(x)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

REAL(KIND=wp) :: Rstab2_5

! Input arguments

REAL(KIND=wp), INTENT(IN) :: &
 &  x            !< stability function argument ('N2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)

!===================================================================================================

Rstab2_5 = -2._wp/3._wp*Ctt*(-4._wp*C1*Fu*x+2._wp*C2*Fu*x+4._wp*H1*Fu*x  &
 &         -3._wp*Ctt*H1+3._wp*H1*Ft*x*Ctt                               &
 &         +3._wp*H1*Ct2*x*Ct1*Ctt-3._wp*Fu*x*Ct1)

!===================================================================================================

END FUNCTION Rstab2_5

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Numerator of the stability function used to compute scalar fluxes
!! within the framework of a one-equation level 2.5 scheme.
!!

ELEMENTAL FUNCTION Pstab2_5(x, y)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

REAL(KIND=wp) :: Pstab2_5

! Input arguments

REAL(KIND=wp), INTENT(IN) :: &
 &  x        , & !< stability function argument ('N2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)
 &  y            !< stability function argument ('S2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)

!===================================================================================================

Pstab2_5 = -2._wp*(Fu*x+2._wp*C2*y*C1*Ctt-Ct2*y*Ctt*H1-Ctt+Ctt*C2*D*y)

!===================================================================================================

END FUNCTION Pstab2_5

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

!>
!! Denominator of the stability function used to compute Reynolds stress and scalar fluxes
!! within the framework of a one-equation level 2.5 scheme.
!!

ELEMENTAL FUNCTION Qstab2_5(x, y)

!===================================================================================================

IMPLICIT NONE

!===================================================================================================

REAL(KIND=wp) :: Qstab2_5

! Input arguments

REAL(KIND=wp), INTENT(IN) :: &
 &  x        , & !< stability function argument ('N2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)
 &  y            !< stability function argument ('S2tau2') [ - ]
                 !< (square of buoyancy frequency times square of return-to-isotropy time scale)

!===================================================================================================

Qstab2_5 = -7._wp*Ctt*Fu*x-3._wp*Ft*x*Ctt*Ctt+3._wp*Ctt*Ctt-3._wp*Ct2*y*Ct1*Ctt*Ctt-3._wp*C2*Ctt*Ctt*C1*y  &
 & -3._wp*C2*Ctt*Ctt*D*y+3._wp*Fu*x*x*Ft*Ctt+4._wp*Fu*Fu*x*x-4._wp*C1*Ct2*y*Fu*x*Ctt                       &
 & +2._wp*C2*Ct2*y*Fu*x*Ctt+3._wp*C2*Ctt*Ctt*C1*y*Ft*x+3._wp*C2*Ctt*Ctt*C1*y*Ct2*y*Ct1                     &
 & +4._wp*C2*Ctt*C1*y*Fu*x+3._wp*C2*Ctt*Ctt*D*y*Ft*x+3._wp*C2*Ctt*Ctt*D*y*y*Ct2*Ct1                        &
 & +4._wp*C2*Ctt*D*y*Fu*x-3._wp*C2*y*C1*Ctt*Ctt+3._wp*C2*y*C1*Ctt*Ctt*Ft*x                                 &
 & +3._wp*C2*y*y*C1*Ctt*Ctt*Ct2*Ct1+4._wp*C2*y*C1*Ctt*Fu*x

!===================================================================================================

END FUNCTION Qstab2_5

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890

END MODULE mo_turb_tkesv

!234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890
