! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!
!
! This module contains common definitions,
! configuration switches,
! and disposable constants and parameters
! of the Turbulence Kinetic Energy - Scalar Variance (TKESV)
! turbulence parameterization scheme.
!
! A detailed description of the scheme is given in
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
! N.B. "All constants are tunable, but some constants are more tunable than others".
! Although most constants (parameters) of the TKESV scheme are considered as disposable (tunable),
! their values cannot be specified arbitrarily.
! Some constants are closely related to each other and setting them incorrectly
! may lead to violation of important physical and mathematical constraints.
! If you change values of some constants/parameters of the TKESV scheme,
! make sure you understand what you are doing.
!
!

!===================================================================================================

MODULE mo_data_tkesv

!===================================================================================================

  USE mo_kind, ONLY :      &
                    & wp , &  ! KIND-type parameter for real variables
                    & i4      ! KIND-type parameter for standard integer variables
! Note that 'i4' is not used at present.

!===================================================================================================

  IMPLICIT NONE

  ! All constants, parameters, and variables defined in this module are public.
  PUBLIC

!===================================================================================================
!
! Declarations

! Unless indicated otherwise,
! all constants and parameters specified below are dimensionless ([-]).

! Note that many declarations are not cast in an optimal way,
! e.g., 3._wp/10._wp is used instead of just 0.3_wp
! and ( )/2._wp is used instead of ( )*0.5_wp.
! It is done deliberately in order to make it easier to recognize the analytical formulations
! of the TKESV scheme.

!---------------------------------------------------------------------------------------------------

! Switches that configure the TKESV scheme

  LOGICAL, PARAMETER ::          &
                                   !
   &  l_tkesv   = .TRUE.       , & !< .TRUE. means that the full-fledged TKESV scheme is used.
                                   !< Otherwise, the scalar variances and scalar covariance are
                                   !< treated diagnostically, which effectively reduces
                                   !< the TKESV scheme to a one-equation TKE scheme.
                                   !
   &  l_timesmth_var = .TRUE.  , & !< .TRUE. means that TKE and scalar (co)variances are smoothed
                                   !< in time using values from previous time step.
                                   !
   &  l_sflight = .TRUE.       , & !< .TRUE. means that somewhat simplified stability functions are used
                                   !< (this version of the scheme is refered to as "TKESVlight").
                                   !
   &  l_inilight = .FALSE.     , & !< .TRUE. means that a somewhat simplified initialization routine is used
                                   !< that is based on the stability functions of TKESVlight.
                                   !
   &  l_qtprog  = .FALSE.      , & !< .TRUE. means that a prognostic equation for total water specific
                                   !< humidiy (quasi-conservative variable) is used;
                                   !< otherwise separate prognostic equations are used for specific
                                   !< humidiy and specific cloud water content (non-conservative variables).
                                   !
   &  l_tclsflx = .FALSE.      , & !< .TRUE. means that turbulence anisotropy is accounted for
                                   !< (very approximately) in the formulations of the buoyancy
                                   !< contributions to the pressure terms in the scalar-flux equations
                                   !< (cf. two-component limit constraints).
                                   !
   &  l_tkmintro = .TRUE.      , & !< .TRUE. means that the diffusion coefficients for mean fields
                                   !< computed by the TKESV scheme are limited from below by ad hoc
                                   !< minimum diffusion coefficients that are dependent on
                                   !< the gradient Richardson number;
                                   !< these minimum diffusivities are applied in the troposphere.
                                   !
   &  l_tkminstr = .TRUE.      , & !< .TRUE. means that minimum diffusion coeffecients
                                   !< are applied in the stratosphere.
                                   !
   &  l_tkeshshr = .TRUE.      , & !< .TRUE. means that the TKE source due to horizontal velocity shear
                                   !< is accounted for.
                                   !
   &  l_tkessso = .TRUE.       , & !< .TRUE. means that the TKE source due to SSO effects
                                   !< is accounted for.
                                   !
   &  l_tvm_sfcflx = .FALSE.       !< .TRUE. means that the surface-layer transfer velocity is computed
                                   !< using input value of the surface momentum flux
                                   !< (only neede for Dirichlet surface b.c. for mean wind)

  INTEGER, PARAMETER ::                &
                                          !< Three length-scale parameterizations can be used
                                          !< within the framework of the TKESV scheme.
    &  iBlackadar   = 1              , &  !< 'iBlackadar' is the conventional Blackadar formulation.
    &  iBlackadarN  = 2              , &  !< 'iBlackadarN' is the Blackadar-type formulation that
                                          !< includes the limitation by the buoyancy length scale
                                          !< where the buoyancy stratification is stable.
    &  iNonLocal    = 3              , &  !< 'iNonLocal' is the non-local formulation.
    &  i_lengthtype = iBlackadarN         !< Switch that sets the length-scale parameterization.

  INTEGER, PARAMETER ::                &
                                          !< Four cloud parameterizations can be used
                                          !< within the framework of the TKESV scheme.
                                          !< A cloud parameterization serves to account for
                                          !< the effect of latent heat release/consumption on the buoyancy terms
                                          !< in the Reynolds-stress and scalar-flux equations.
    &  iGauss       = 1              , &  !< 'iGauss' is the quasi-Gaussian scheme.
    &  iCuijpers    = 2              , &  !< 'iCuijpers' and 'iBechtold' are two versions of the scheme
    &  iBechtold    = 3              , &  !< that interpolates between the quasi-Gaussian and
                                          !< the exponential-tail formulations, the latter one accounts,
                                          !< in an approximate way, for the effect of shallow cumuli.
    &  iDoubleGauss = 4              , &  !< 'iDoubleGauss' is a three-parameter double-Gaussian scheme;
                                          !< this option requires that the s-variable skewness be predicted (diagnosed).
    &  i_sgscld     = iBechtold           !< Switch that sets the cloud parameterization.

!---------------------------------------------------------------------------------------------------

! Index of vertical level above which turbulent mixing is ignored (must be greater than 1)

  INTEGER, PARAMETER :: &
    &  k_st = 2            !<

!---------------------------------------------------------------------------------------------------

! Implicitness factors in the tridiagonal equation systems for various progostic variables
! (0 - explicit scheme, 1 - implicit scheme, 1/2 - Crank-Nicolson scheme)

! Implicit scheme
  REAL (KIND = wp), PARAMETER :: &
    &  impl_tke      = 1.0_wp  , &  !< Implicitness factor for TKE
    &  impl_sv       = 1.0_wp  , &  !< Implicitness factor for scalar (co)varainces
    &  impl_meansclr = 1.0_wp  , &  !< Implicitness factor for mean scalar quantities
    &  impl_meanwind = 1.0_wp       !< Implicitness factor for components of mean wind

!---------------------------------------------------------------------------------------------------

! Factor used for time-filtering of TKE and scalar (co)variances
! (must be greater than 0, 1 - no filtering)

  REAL (KIND = wp), PARAMETER :: &
    &  ftimesmth_var = 0.90_wp       !< Time smoothing factor for TKE and scalar (co)variances

!---------------------------------------------------------------------------------------------------

! Limiting factor for surface-layer transfer velocity for mean wind
! if Dirichlet surface b.c. is used

  REAL (KIND = wp), PARAMETER :: &
    &  flim_tvm_sfcflx = 5.0E-02_wp  !< Limiting factor for 'tvm' [-]

!---------------------------------------------------------------------------------------------------

! Constants in the log-layer relations

  REAL (KIND = wp), PARAMETER :: &
    &  ckappa_ts   = 0.40_wp   , &  !< Von Karman constant
    &  ctkelog_ts  = 3.33_wp   , &  !< Constant that relates the TKE with the square of the surface
                                    !< friction velocity in the logarithmic surface layer
    &  ctkessl_ts  = 2.75_wp        !< Reduced value of 'ctkelog_ts' used in stably-stratified layers

!---------------------------------------------------------------------------------------------------

! Constants in the TKE equation

! Note that 'ctkedif_ts' in the TKE equation is two times larger than
! 'cttdif_ts', 'cqqdif_ts' and 'ctqdif_ts' in the scalar-(co)variance equations.

  REAL (KIND = wp), PARAMETER ::                  &
    &  ctkedif_ts      = 0.20_wp                , &  !< Diffusion (third-order transport) term
    &  ctkediss_ts     = ctkelog_ts**(-1.5_wp)  , &  !< Dissipation term
                                                     !< (estimate based on log-layer scaling)
    &  ctkedissssl_ts  = ctkessl_ts**(-1.5_wp)       !< Dissipation term
                                                     !< (modified value for stably-stratified layers)

!---------------------------------------------------------------------------------------------------

! Constants in the equations for scalar variances and scalar covariance
! (currently 'cqqdif_ts' and 'ctqdif_ts' are equal to 'cttdif_ts')

  REAL (KIND = wp), PARAMETER ::              &
    &  cttdif_ts  = 0.10_wp                 , &  !< Diffusion term, <tt> equation
    &  crtau_ts   = 2.0_wp/9.0_wp                !< Dissipation time scale ratio (tau_ss/tau_eps)

!---------------------------------------------------------------------------------------------------

! Constants in the Reynolds-stress (departure-from-isotropy tensor) equation
! (in the parameterization of the pressure-scrambling term)

  REAL (KIND = wp), PARAMETER ::         &
    &  cpurio_ts   = 1.8_wp            , & !< Pressure-scrambling term, return-to-isotropy part
    &  cpus1_ts    = 4._wp/5._wp       , & !< Pressure-scrambling term, shear part 1
    &  cpubu_ts    = 3._wp/10._wp          !< Pressure-scrambling term, buoyancy part

  REAL (KIND = wp), PARAMETER ::         &
    &  calpha5_ts  = -1._wp/10._wp         !< Constant required to specify other constants in the
                                           !< formulations of the pressure-scrambling term
                                           !< in the <u_i u_j> equation

! Alternative estimate; calpha5_ts is determined using the log-layer constraints
! (see Mironov and Machulskaya 2017).
!    &  calpha5_ts  = (1._wp/22._wp)                                            &
!    &              * ( 1._wp-SQRT( 1._wp+11._wp                                &
!    &              * (1._wp+(9._wp*cpurio_ts/4._wp)*(4._wp/3._wp-cpus1_ts)     &
!    &              - (9._wp/2._wp)*(cpurio_ts/ctkelog_ts)**2) ) )

  REAL (KIND = wp), PARAMETER ::         &
    &  cpus2_ts    = -6._wp*calpha5_ts , & !< Pressure-scrambling term, shear part 2
    &  cpus3_ts    = (2._wp/3._wp)       &
    &    *(2._wp+7._wp*calpha5_ts)         !< Pressure-scrambling term, shear part 3

! Coriolis effects in the Reynolds-stress (departure-from-isotropy tensor) equation are ignored.
!  REAL (KIND = wp), PARAMETER ::           &
!    &  cpuco_ts    = cpus3_ts/2._wp          !< Pressure-scrambling term, Coriolis part

!---------------------------------------------------------------------------------------------------

! Constants in the scalar-flux equations
! (in the parameterization of the pressure-scrambling term in the <u_i t> equation;
! the same constants are used in the <u_i q> equation).

  REAL (KIND = wp), PARAMETER ::         &
    &  cptrio_ts   = 5.0_wp            , & !< Pressure-scrambling term, return-to-isotropy part
    &  cpts1_ts    = 3._wp/5._wp       , & !< Pressure-scrambling term, shear part 1
    &  cpts2_ts    = 1._wp             , & !< Pressure-scrambling term, shear part 2
    &  cptbu_ts    = 1._wp/3._wp           !< Pressure-scrambling term, buoyancy part

! Coriolis effects in the scalar-flux equations are ignored.
!  REAL (KIND = wp), PARAMETER ::           &
!    &  cptco_ts    = cpts2_ts/2._wp          !< Pressure-scrambling term, Coriolis part

!---------------------------------------------------------------------------------------------------

! Constants and parameters in the length-scale formulations

  REAL (KIND = wp), PARAMETER ::   &
    &  clbuo_ts    = 1.0_wp      , & !< Constant in the formulation of the buoyancy length scale
    &  linfty_ts   = 200._wp     , & !< Maximum value of the length scale
                                     !< in the Blackadar-type formulations [m]
    &  lz0flag     = 1._wp           !< If 'lz0flag=1', distance from the surface
                                     !< used in the computation of length scale
                                     !< is increased by the value of 'z_0' ('lz0flag=0' otherwise).

! N.B. 'lz0flag=1' is used by analogy to the TKE turbulence scheme used operationally within ICON.
! The idea is not physically sound, however, and (strictly speaking) should not be used.
! An improved, more physically justified formulation is needed.
! For example, in weak-wind regimes a near-surface formulation, 'l = \kappa z',
! characteristic of logarithmic sub-layer is no longer valid.

!---------------------------------------------------------------------------------------------------

! Constants and parameters in the cloud parameterizations

  REAL (KIND = wp), PARAMETER ::      &
    &  clc_diag_ts   = 0.5_wp       , &  !< Cloud cover at grid-scale saturation (computed using
                                         !< the linearized saturation specific humidity curve)
                                         !< in the quasi-Gaussian scheme
    &  q_crit_ts     = 1.6_wp       , &  !< Critical value of normalized undersaturation
                                         !< in the quasi-Gaussian scheme
    &  q_max_ts      = q_crit_ts*     &  !< Critical value of normalized oversaturation
    &  (1.0_wp/clc_diag_ts-1.0_wp)  , &  !< in the quasi-Gaussian scheme
    &  q_crit_exp_ts = -2._wp       , &  !< Critical value of normalized undersaturation
                                         !< in the exponential-tail formulation
                                                  !< Constants in the Naumann et al. (2013)
                                                  !< double-Gaussian scheme
    &  alpha_cld_ts = 2.0_wp                 , &  !<
    &  gamma1_ts    = 0.8_wp                 , &  !<
    &  gamma2_ts    = 0.5_wp                 , &  !<
    &  gamma3_ts    = 0.7_wp                 , &  !<
    &  c_minf_ts    = gamma3_ts**3*            &
    &    (2._wp-gamma3_ts)**3                , &  !<
    &  c_pinf_ts    = 0.78125_wp             , &  !<
    &  c_m0_ts      = 8._wp*gamma3_ts**3/      &
    &    (alpha_cld_ts*SQRT(alpha_cld_ts))   , &  !<
    &  c_p0_ts      = 8._wp*gamma2_ts**3/      &
    &    (alpha_cld_ts*SQRT(alpha_cld_ts))   , &  !<
    &  pow1_ts      = 0.66_wp                , &  !<
    &  pow2_ts      = 0.64_wp                     !<

!---------------------------------------------------------------------------------------------------

! Constants in various ad hoc approximations

! Constants in the "ATAN" approximations meant to account for turbulence anisotropy
! in stably stratified layers as turbulence tends towards the two-component limit state
! ('Ri' is the gradient Richardson number, 'N2tau2' is the squared product
! of the buoyancy frequency and the turbulence time scale)
  REAL (KIND = wp), PARAMETER :: &
    &  csslani_slope_ts = 2.5E+02_wp  , &  !< Approximation in terms of temperature gradient, slope
    &  csslani_shift_ts = 3.0E-02_wp  , &  !< Approximation in terms of temperature gradient, shift
    &  tclRI_slope_ts = 5.0_wp        , &  !< Approximation in terms of Ri, slope
    &  tclRI_shift_ts = 1.0_wp        , &  !< Approximation in terms of Ri, shift
    &  tclN2tau2_slope_ts = 1.5_wp    , &  !< Approximation in terms of N2tau2, slope
    &  tclN2tau2_shift_ts = 4.0_wp         !< Approximation in terms of N2tau2, shift

!---------------------------------------------------------------------------------------------------

! Security constants
! Note that high accuracy is required to solve cubic equation ('csmall_ce' is very small);
! care is required, however, to avoid a conflict with single precision

  REAL (KIND = wp), PARAMETER ::      &
    &  csmall_ts     = 1.0E-25_wp   , &  !< Small number
    &  csmall_ce     = 1.0E-37_wp   , &  !< Small number used to solve cubic equation
    &  small_cld_ts  = 1.0E-04_wp   , &  !< Small number used in cloud schemes
    &  tkemin_ts     = 5.0E-05_wp   , &  !< Minimum value of TKE [m^{2} s^{-2}]
    &  tkemax_ts     = 3.0E+03_wp   , &  !< Maximum value of TKE [m^{2} s^{-2}]
    &  ttvarmax_ts   = 3.0E+03_wp   , &  !< Maximum value of temperature variance [K^{2}}]
    &  ctlmin_ts     = 1.0E-03_wp   , &  !< Minimum value of the sum of t_l-t_v and q_t-t_v covariances [K^{2}]
                                         !< (both covariances are multiplied by thermodynamic factors)
    &  tau_ri_ref    = 3.0E+02_wp   , &  !< Reference value of return-to-isotropy time scale [s]
    &  Ri_freeconv   = -1.0E+02_wp  , &  !< Threshold value of Ri used to compute stability functions
                                         !< in shear free convection
    &  lrg_stbfnc3p0 = 1.5_wp       , &  !< Threshold used to clip TKESV stability functions
    &  lrg_sfreg3p0  = 0.5_wp       , &  !< Threshold used to decide as to regularization of TKESV stability functions
    &  lrg_stbfnc2p5 = 1.0E+01_wp        !< Threshold used to clip stability functions of the level 2.5 scheme

!---------------------------------------------------------------------------------------------------

! Parameters and constants used within initialization routines

  INTEGER, PARAMETER :: &
    &  niter_init_alg = 2 , &  !< Number of iterations performed to initialize TKE and scalar (co)variances
                               !< using algebraic formulations
    &  niter_init_dif = 0      !< Number of iterations performed to initialize TKE and scalar (co)variances
                               !< using diffusion equations

!---------------------------------------------------------------------------------------------------

! Various numbers used in the TKESV code

  REAL (KIND = wp), PARAMETER ::          &
    &  pi       = 3.141592653589793_wp  , &  !< pi number
    &  pi_o_2   = pi/2._wp              , &  !< pi/2
    &  pi_o_3   = pi/3._wp              , &  !< pi/3
    &  cn1o3    = 1.0_wp/3.0_wp         , &  !< 1/3
    &  cn2o3    = 2.0_wp/3.0_wp         , &  !< 2/3
    &  cn4o3    = 4.0_wp/3.0_wp         , &  !< 4/3
    &  sqrt2    = SQRT(2._wp)           , &  !< Square root of 2
    &  sqrt2pi  = SQRT(2._wp*pi)             !< Square root of 2*pi

!---------------------------------------------------------------------------------------------------

! Derived constants used to compute the stability functions in the diagnostic
! formulations of the Reynolds stress and scalar fluxes

  REAL (KIND = wp), PARAMETER ::                &
    &  cmsfs1_ts   = ((4._wp/3._wp)-cpus1_ts)   &  !< Derived constant, used in
    &                /cpurio_ts               , &  !< the Reynolds-stress stability function
    &  cssfrio_ts  = 2._wp/(3._wp*cptrio_ts)  , &  !< Derived constant, used in
                                                   !< the "gradient" scalar-flux stability function
    &  cssfngbu_ts  = (1._wp-cptbu_ts)          &  !< Derived constant, used in the "non-gradient"
    &                 /cptrio_ts                   !< (buoyancy) part of the scalar-flux stability function

!---------------------------------------------------------------------------------------------------

! Derived constants used to compute the stability functions in the diagnostic
! formulations of the Reynolds stress and scalar fluxes

  REAL (KIND = wp), PARAMETER ::                                        &
    &  Ct1_ts  = (1._wp/cptrio_ts)*(1._wp-(cpts1_ts+cpts2_ts)/2._wp)  , &  !<
    &  Ct2_ts  = (1._wp/cptrio_ts)*(-cpts1_ts+cpts2_ts)/2._wp         , &  !<
    &  Cu1_ts  = (1._wp/cpurio_ts)*(1.-(3._wp/4._wp)*cpus1_ts)        , &  !<
    &  Cu2_ts  = (1._wp/cpurio_ts)*(1.-(cpus2_ts+cpus3_ts)/2._wp)     , &  !<
    &  Cu3_ts  = (1._wp/cpurio_ts)*(-cpus2_ts+cpus3_ts)/2._wp         , &  !<
    &  Cu4_ts  = -2._wp/(3._wp*cpurio_ts)*(1._wp-cpus2_ts)            , &  !<
    &  Ft_ts   = (1._wp/cptrio_ts)*(1._wp-cptbu_ts)                   , &  !<
    &  Fu_ts   = (1._wp/cpurio_ts)*(1._wp-cpubu_ts)                   , &  !<
    &  C1_ts   = (1._wp/cpurio_ts)*(1._wp-(cpus2_ts+cpus3_ts)/2._wp)  , &  !<
    &  C2_ts   = (1._wp/cpurio_ts)*(-cpus2_ts+cpus3_ts)/2._wp         , &  !<
    &  D_ts    = -2._wp/(3._wp*cpurio_ts)*(1._wp-cpus2_ts)            , &  !<
    &  H1_ts   = (1._wp/cpurio_ts)*(1._wp-(3._wp/4._wp)*cpus1_ts)     , &  !<
    &  H2_ts   = C2_ts*(2._wp*C1_ts+D_ts)+C1_ts*(2._wp*C2_ts+D_ts)    , &  !<
    &  H3_ts   = 2._wp*C1_ts+D_ts                                     , &  !<
    &  H4_ts   = 2._wp*Ft_ts+(4._wp/3._wp)*H2_ts                      , &  !<
    &  H5_ts   = C1_ts-(1._wp/2._wp)*C2_ts+(3._wp/4._wp)*Ct1_ts            !<

!---------------------------------------------------------------------------------------------------

! TKESVlight: configuration parameter and
! derived constants used to compute the equilibrium TKE of the level 2.p scheme and
! the Reynolds-stress and scalar-fluxe stability functions.
! Note that a constant 'R_tau' (='crtau_ts') is used for the intitalization.

  INTEGER, PARAMETER :: &
    &  niter_tke2 = 3    !< Number of interations used within the framework of TKESVlight
                         !< to compute TKE of the level 2.p scheme

  REAL (KIND = wp), PARAMETER ::                                                           &
    &  c1_lt  = (1._wp-cpubu_ts)/(cpurio_ts*cptrio_ts)                                   , & !<
    &  c2_lt  = 2._wp/(3._wp*cptrio_ts)                                                  , & !<
    &  cu_lt  =  ((4._wp/3._wp)-cpus1_ts)/(2._wp*cpurio_ts*cptrio_ts)                    , & !<
    &  cb_lt  = (1._wp-cptbu_ts)/cptrio_ts                                               , & !<
    &  cs1_lt = (1._wp-cpts1_ts)/(2._wp*cptrio_ts) + (1._wp-cpts2_ts)/(2._wp*cptrio_ts)  , & !<
    &  cs2_lt = (1._wp-cpts1_ts)/(2._wp*cptrio_ts) - (1._wp-cpts2_ts)/(2._wp*cptrio_ts)  , & !<
    &  cl4S2N2_lt = 2._wp*((7._wp*c1_lt/3._wp)+c2_lt)*(cu_lt*cptrio_ts+cs1_lt*cs2_lt)  &     !<
    &             + 4._wp*(cu_lt*cs2_lt+c1_lt*c2_lt*cptrio_ts*cs1_lt                   &     !<
    &             - (4._wp*c1_lt/3._wp)*cu_lt*cptrio_ts)                                 , & !<
    &  cl4S2N2_tke2_lt = 2._wp*crtau_ts*cb_lt  &                                             !<
    &                  * (2._wp*(cu_lt*cptrio_ts+cs1_lt*cs2_lt)-4._wp*cu_lt*cptrio_ts)       !<

!===================================================================================================

END MODULE mo_data_tkesv
