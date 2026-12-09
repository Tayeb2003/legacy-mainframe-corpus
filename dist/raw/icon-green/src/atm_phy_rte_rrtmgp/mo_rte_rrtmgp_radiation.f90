! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Module to provide interface to radiation routines.
!
! Remarks
!   This module contains routines that provide the interface between ECHAM
!   and the radiation code.  Mostly it organizes and calculates the
!   information necessary to call the radiative transfer solvers of the
!   the rte-rrtmgp version (R. Pinus).
!
!         Sebastian Rast, MPI-M, Hamburg (2019-08-06): Renamings for
!              separation of this routine from former rte_rrtmgp code.
!
! Origin
!     This code is based on a former rte_rrtmgp implementation.

MODULE mo_rte_rrtmgp_radiation

  USE mo_kind,                ONLY: wp

  USE mo_aes_rad_config,      ONLY: aes_rad_config
  USE mo_coupling_config,     ONLY: is_coupled_to_aero

  USE mo_cloud_gas_profiles,  ONLY: gas_profiles, cloud_profiles

  USE mo_rte_rrtmgp_interface,ONLY: rte_rrtmgp_interface

  USE mtime,                  ONLY: datetime

  USE mo_timer,               ONLY: ltimer, timer_start, timer_stop, timer_rte_rrtmgp_rad

  IMPLICIT NONE

  PRIVATE

  PUBLIC :: rte_rrtmgp_radiation

  CONTAINS

  SUBROUTINE rte_rrtmgp_radiation( &
    jg, jb, jcs, jce, nproma, klev, ntracer, &
    & loland         ,&!< in  land-sea mask. (1. = land, 0. = sea/lakes)
    & loglac         ,&!< in  fraction of land covered by glaciers
    & this_datetime  ,&!< in  actual time step
    & pcos_mu0       ,&!< in  cosine of solar zenith angle
    & alb_vis_dir    ,&!< in  surface albedo for visible range, direct
    & alb_nir_dir    ,&!< in  surface albedo for near IR range, direct
    & alb_vis_dif    ,&!< in  surface albedo for visible range, diffuse
    & alb_nir_dif    ,&!< in  surface albedo for near IR range, diffuse
    & emissivity     ,&!< in surface longwave emissivity
    & tk_sfc         ,&!< in  grid box mean surface temperature
    & zf             ,&!< in  geometric height at full level      [m]
    & zh             ,&!< in  geometric height at half level      [m]
    & dz             ,&!< in  geometric height thickness of layer [m]
    & pp_hl          ,&!< in  pressure at half levels at t-dt [Pa]
    & pp_fl          ,&!< in  pressure at full levels at t-dt [Pa]
    & lts            ,&!< out lower troposheric stability  [K]
    & cinhoml        ,&!< out cloud liquid water inhomogeneity
    & tk_fl          ,&!< in  tk_fl  = temperature at full level at t-dt
    & xm_air         ,&!< in  air mass in layer [kg/m2]
    & xq_trc         ,&!< in  tracer  mass fraction [kg/kg]
    & xv_ozn         ,&!< out ozone volume mixing ratio [mol/mol]
    !
    & reff_ice       ,&!< inout  effective radius of cloud ice (Fu needles) [m]
    & cdnc           ,&!< in  cloud droplet number concentration
    !
    & lw_dnw_clr     ,&!< out clear-sky downward longwave  at all levels
    & lw_upw_clr     ,&!< out clear-sky upward   longwave  at all levels
    & sw_dnw_clr     ,&!< out clear-sky downward shortwave at all levels
    & sw_upw_clr     ,&!< out clear-sky upward   shortwave at all levels
    & lw_dnw         ,&!< out all-sky   downward longwave  at all levels
    & lw_upw         ,&!< out all-sky   upward   longwave  at all levels
    & sw_dnw         ,&!< out all-sky   downward shortwave at all levels
    & sw_upw         ,&!< out all-sky   upward   shortwave at all levels
    !
    & q_rlw          ,&!< out all-sky longwave  heating at all full levels
    & q_rsw          ,&!< out all-sky shortwave heating at all full levels
    & q_rad          ,&!< out all-sky radiative heating at all full levels
    !
    & lw_up_toa      ,&!< out all-sky upward   longwave flux at top of atmosphere
    & lw_nt_toa      ,&!< out all-sky net      longwave flux at top of atmosphere
    & lw_dn_sfc      ,&!< out all-sky downward longwave flux at surface
    & lw_up_sfc      ,&!< out all-sky upward   longwave flux at surface
    & lw_nt_sfc      ,&!< out all-sky net      longwave flux at surface
    !
    & lw_up_toa_clr  ,&!< out clear-sky upward   longwave flux at top of atmosphere
    & lw_nt_toa_clr  ,&!< out clear-sky net      longwave flux at top of atmosphere
    & lw_dn_sfc_clr  ,&!< out clear-sky downward longwave flux at surface
    & lw_nt_sfc_clr  ,&!< out clear-sky net      longwave flux at surface
    !
    & sw_dn_toa      ,&!< out all-sky downward shortwave flux at top of atmosphere
    & sw_up_toa      ,&!< out all-sky upward   shortwave flux at top of atmosphere
    & sw_nt_toa      ,&!< out all-sky net      shortwave flux at top of atmosphere
    & sw_dn_sfc      ,&!< out all-sky downward shortwave flux at surface
    & sw_up_sfc      ,&!< out all-sky upward   shortwave flux at surface
    & sw_nt_sfc      ,&!< out all-sky net      shortwave flux at surface
    !
    & sw_up_toa_clr  ,&!< out clear-sky upward   shortwave flux at top of atmosphere
    & sw_nt_toa_clr  ,&!< out clear-sky net      shortwave flux at top of atmosphere
    & sw_dn_sfc_clr  ,&!< out clear-sky downward shortwave flux at surface
    & sw_up_sfc_clr  ,&!< out clear-sky upward   shortwave flux at surface
    & sw_nt_sfc_clr  ,&!< out clear-sky net      shortwave flux at surface
    !
    & vis_dn_dir_sfc ,&!< out all-sky downward direct visible radiation at surface
    & par_dn_dir_sfc ,&!< out all-sky downward direct PAR     radiation at surface
    & nir_dn_dir_sfc ,&!< out all-sky downward direct near-IR radiation at surface
    & vis_dn_dff_sfc ,&!< out all-sky downward diffuse visible radiation at surface
    & par_dn_dff_sfc ,&!< out all-sky downward diffuse PAR     radiation at surface
    & nir_dn_dff_sfc ,&!< out all-sky downward diffuse near-IR radiation at surface
    & vis_up_sfc     ,&!< out all-sky upward visible radiation at surface
    & par_up_sfc     ,&!< out all-sky upward PAR     radiation at surfac
    & nir_up_sfc     ,&!< out all-sky upward near-IR radiation at surface
    !
    & aer_aod_533    ,&!< out  aerosol optical density at 533 nm
    & aer_ssa_533    ,&!< out  single scattering albedo at 533 nm
    & aer_asy_533    ,&!< out  asymmetrie factor at 533 nm
    & aer_aod_2325   ,&!< out  aerosol optical density at 2325 nm
    & aer_ssa_2325   ,&!< out  single scattering albedo at 2325 nm
    & aer_asy_2325   ,&!< out  asymmetrie factor at 2325 nm
    & aer_aod_9731    &!< out  aerosol optical density at 9731 nm
    &                 )

    INTEGER, INTENT(in)     :: &
    jg, jb, jcs, jce, nproma, klev, ntracer

    LOGICAL, INTENT(IN)     :: &
    & loland(:),           & !< land mask
    & loglac(:)              !< glacier mask

    TYPE(datetime) :: this_datetime !< actual time step

    REAL(wp), INTENT(IN)    :: &
    & pcos_mu0(:),         & !< cosine of solar zenith angle
    & alb_vis_dir(:),      & !< surface albedo for visible range and direct light
    & alb_nir_dir(:),      & !< surface albedo for NIR range and direct light
    & alb_vis_dif(:),      & !< surface albedo for visible range and diffuse light
    & alb_nir_dif(:),      & !< surface albedo for NIR range and diffuse light
    & emissivity(:),       & !< surface longwave emissivity
    & tk_sfc(:),           & !< Surface temperature
    & zf(:,:),          & !< geometric height at full level      [m]
    & zh(:,:),          & !< geometric height at half level      [m]
    & dz(:,:),          & !< geometric height thickness of layer [m]
    & pp_hl(:,:),       & !< pressure at half levels [Pa]
    & pp_fl(:,:),       & !< Pressure at full levels [Pa]
    & tk_fl(:,:),       & !< Temperature on full levels [K]
    & xm_air(:,:),      & !< air mass in layer [kg/m2]
    & xq_trc(:,:,:),    & !< tracer mass fraction [kg/kg]
    & cdnc(:,:)           !< Cloud drop number concentration
    REAL(wp), INTENT(INOUT) :: &
    & lts(:),           & !< lower troposheric stability  [K]
    & cinhoml(:),       & !< cloud liquid water inhomogeneity
    & reff_ice(:,:),    & !< effective radius of cloud ice [m]
    & xv_ozn(:,:)         !< ozone volume mixing ratio  [mol/mol]

    REAL(wp), TARGET, INTENT(INOUT)   :: &
    & lw_dnw_clr(:,:),& !< Clear-sky downward longwave  at all levels
    & lw_upw_clr(:,:),& !< Clear-sky upward   longwave  at all levels
    & sw_dnw_clr(:,:),& !< Clear-sky downward shortwave at all levels
    & sw_upw_clr(:,:),& !< Clear-sky upward   shortwave at all levels
    & lw_dnw(:,:),    & !< All-sky   downward longwave  at all levels
    & lw_upw(:,:),    & !< All-sky   upward   longwave  at all levels
    & sw_dnw(:,:),    & !< All-sky   downward shortwave at all levels
    & sw_upw(:,:)       !< All-sky   upward   shortwave at all levels

    REAL(wp), TARGET, INTENT(INOUT)   :: &
    & q_rlw(:,:),     & !< all-sky  longwave  heating   at all full levels
    & q_rsw(:,:),     & !< all-sky  shortwave heating   at all full levels
    & q_rad(:,:)        !< all-sky  radiative heating   at all full levels

    REAL (wp), INTENT (INOUT) :: &
    & lw_up_toa(:),     &!< all-sky upward   longwave flux at top of atmosphere
    & lw_nt_toa(:),     &!< all-sky net      longwave flux at top of atmosphere
    & lw_dn_sfc(:),     &!< all-sky downward longwave flux at surface
    & lw_up_sfc(:),     &!< all-sky upward   longwave flux at surface
    & lw_nt_sfc(:)       !< all-sky net      longwave flux at surface
    !
    REAL (wp), INTENT (INOUT) :: &
    & lw_up_toa_clr(:), &!< clear-sky upward   longwave flux at top of atmosphere
    & lw_nt_toa_clr(:), &!< clear-sky net      longwave flux at top of atmosphere
    & lw_dn_sfc_clr(:), &!< clear-sky downward longwave flux at surface
    & lw_nt_sfc_clr(:)   !< clear-sky net      longwave flux at surface
    !
    REAL (wp), INTENT (INOUT) :: &
    & sw_dn_toa(:),     &!< all-sky downward shortwave flux at top of atmosphere
    & sw_up_toa(:),     &!< all-sky upward   shortwave flux at top of atmosphere
    & sw_nt_toa(:),     &!< all-sky net      shortwave flux at top of atmosphere
    & sw_dn_sfc(:),     &!< all-sky downward shortwave flux at surface
    & sw_up_sfc(:),     &!< all-sky upward   shortwave flux at surface
    & sw_nt_sfc(:)       !< all-sky net      shortwave flux at surface

    REAL (wp), INTENT (INOUT) :: &
    & sw_up_toa_clr(:), &!< clear-sky upward   shortwave flux at top of atmosphere
    & sw_nt_toa_clr(:), &!< clear-sky net      shortwave flux at top of atmosphere
    & sw_dn_sfc_clr(:), &!< clear-sky downward shortwave flux at surface
    & sw_up_sfc_clr(:), &!< clear-sky upward   shortwave flux at surface
    & sw_nt_sfc_clr(:)   !< clear-sky net      shortwave flux at surface

    REAL (wp), INTENT (INOUT) :: &
    & vis_dn_dir_sfc(:)    , & !< Diffuse downward flux surface visible radiation
    & par_dn_dir_sfc(:)    , & !< Diffuse downward flux surface PAR
    & nir_dn_dir_sfc(:)    , & !< Diffuse downward flux surface near-infrared radiation
    & vis_dn_dff_sfc(:)    , & !< Direct  downward flux surface visible radiation
    & par_dn_dff_sfc(:)    , & !< Direct  downward flux surface PAR
    & nir_dn_dff_sfc(:)    , & !< Direct  downward flux surface near-infrared radiation
    & vis_up_sfc    (:)    , & !< Upward  flux surface visible radiation
    & par_up_sfc    (:)    , & !< Upward  flux surface PAR
    & nir_up_sfc    (:)    , & !< Upward  flux surface near-infrared radiation
    & aer_aod_533   (:,:)  , & !< aerosol optical density at 533 nm
    & aer_ssa_533   (:,:)  , & !< single scattering albedo at 533 nm
    & aer_asy_533   (:,:)  , & !< asymmetrie factor at 533 nm
    & aer_aod_2325  (:,:)  , & !< aerosol optical density at 2325 nm
    & aer_ssa_2325  (:,:)  , & !< single scattering albedo at 2325 nm
    & aer_asy_2325  (:,:)  , & !< asymmetrie factor at 2325 nm
    & aer_aod_9731  (:,:)      !< aerosol optical density at 9731 nm


    REAL (wp) ::      &
         !< general remark: volume mixing ratio always means
         !< (moles tracer)/(moles dry air)
    & xvmr_vap(nproma,klev),           & !< water vapor volume mixing ratio
    & xm_liq(nproma,klev),             & !< cloud water mass in layer [kg/m2]
    & xm_ice(nproma,klev),             & !< cloud ice   mass in layer [kg/m2]
    & xvmr_co2(nproma,klev),           & !< CO2 volume mixing ratio
    & xvmr_o3(nproma,klev),            & !< O3  volume mixing ratio
    & xvmr_o2(nproma,klev),            & !< O2  volume mixing ratio
    & xvmr_ch4(nproma,klev),           & !< CH4 volume mixing ratio
    & xvmr_n2o(nproma,klev),           & !< N2O volume mixing ratio
    & xvmr_cfc(nproma,klev,2)            !< CFC volume mixing ratio

    REAL (wp) :: tk_hl(nproma,klev+1)

    REAL (wp) :: pp_sfc(nproma)

    INTEGER   :: jl, jk

    !$ACC DATA PRESENT(xv_ozn) &
    !$ACC   PRESENT(lw_dnw, lw_upw, sw_dnw, sw_upw) &
    !$ACC   PRESENT(q_rlw, q_rsw, q_rad) &
    !$ACC   CREATE(pp_sfc, tk_hl, xm_liq, xm_ice) &
    !$ACC   CREATE(xvmr_vap, xvmr_co2, xvmr_o3, xvmr_o2, xvmr_ch4) &
    !$ACC   CREATE(xvmr_n2o, xvmr_cfc)

    IF (ltimer) CALL timer_start(timer_rte_rrtmgp_rad)

    CALL calculate_temperature_pressure(jcs, jce, nproma, klev, &
      pp_hl(:,:), pp_fl(:,:), tk_fl(:,:), tk_sfc(:), pp_sfc, tk_hl)

    CALL gas_profiles ( jg,           jb,                    jcs,             &
                      & jce,          nproma,                klev,            &
                      & ntracer,      this_datetime,         pp_hl,           &
                      & pp_fl,        xq_trc,                                 &
                      & xvmr_vap,     xvmr_co2,              xvmr_o3,         &
                      & xvmr_o2,      xvmr_ch4,              xvmr_n2o,        &
                      & xvmr_cfc                                              )
    !
    !$ACC PARALLEL LOOP DEFAULT(PRESENT) GANG VECTOR COLLAPSE(2) ASYNC(1)
    DO jk=1,klev
      DO jl=jcs,jce
        xv_ozn(jl,jk) = xvmr_o3(jl,jk)
      END DO
    END DO
    !$ACC END PARALLEL LOOP

    CALL cloud_profiles ( jg,           jcs,            jce,              &
         &                klev,         xq_trc, xm_air,                   &
         &                xm_liq,       xm_ice                            )

    CALL rte_rrtmgp_interface(jg, jb, jcs, jce, nproma, klev             ,&
      aes_rad_config(jg)%irad_aero                                       ,&
      aes_rad_config(jg)%lrad_aero_diag   ,is_coupled_to_aero()          ,&
      loland          ,loglac          ,this_datetime                    ,&
      pcos_mu0                                                           ,&
      alb_vis_dir     ,alb_nir_dir     ,alb_vis_dif     ,alb_nir_dif     ,&
      emissivity                                                         ,&
      zf              ,zh              ,dz                               ,&
      pp_sfc          ,pp_fl           ,pp_hl                            ,&
      tk_sfc          ,tk_fl           ,tk_hl                            ,&
      lts             ,cinhoml                                           ,&
      xvmr_vap        ,xm_liq          ,xm_ice                           ,&
      reff_ice                                                           ,&
      cdnc                                                               ,&
      xvmr_co2        ,xvmr_ch4        ,xvmr_n2o        ,xvmr_cfc        ,&
      xvmr_o3         ,xvmr_o2                                           ,&
      lw_upw          ,lw_upw_clr      ,lw_dnw          ,lw_dnw_clr      ,&
      sw_upw          ,sw_upw_clr      ,sw_dnw          ,sw_dnw_clr      ,&
      q_rlw           ,q_rsw           ,q_rad                            ,&
                       lw_up_toa       ,lw_nt_toa                        ,&
      lw_dn_sfc       ,lw_up_sfc       ,lw_nt_sfc                        ,&
                       lw_up_toa_clr   ,lw_nt_toa_clr                    ,&
      lw_dn_sfc_clr                    ,lw_nt_sfc_clr                    ,&
      sw_dn_toa       ,sw_up_toa       ,sw_nt_toa                        ,&
      sw_dn_sfc       ,sw_up_sfc       ,sw_nt_sfc                        ,&
                       sw_up_toa_clr   ,sw_nt_toa_clr                    ,&
      sw_dn_sfc_clr   ,sw_up_sfc_clr   ,sw_nt_sfc_clr                    ,&
      vis_dn_dir_sfc  ,par_dn_dir_sfc  ,nir_dn_dir_sfc                   ,&
      vis_dn_dff_sfc  ,par_dn_dff_sfc  ,nir_dn_dff_sfc                   ,&
      vis_up_sfc      ,par_up_sfc      ,nir_up_sfc                       ,&
      aer_aod_533     ,aer_ssa_533     ,aer_asy_533                      ,&
      aer_aod_2325    ,aer_ssa_2325    ,aer_asy_2325                     ,&
      aer_aod_9731                                                       )

    !$ACC WAIT
    !$ACC END DATA
    !-------------------------------------------------------------------

    IF (ltimer) CALL timer_stop(timer_rte_rrtmgp_rad)

  END SUBROUTINE rte_rrtmgp_radiation
  !---------------------------------------------------------------------

  !---------------------------------------------------------------------
  SUBROUTINE calculate_temperature_pressure (               &
      & jcs           ,&!< in  start index for loop over block
      & jce           ,&!< in  end   index for loop over block
      & kbdim         ,&!< in  dimension of block over cells
      & klev          ,&!< in  number of full levels = number of layers
      & pp_hl         ,&! in
      & pp_fl         ,&
      & tk_fl         ,&
      & tk_sfc        ,&
      & pp_sfc        ,& ! out
      & tk_hl   )


    INTEGER, INTENT(in) :: &
      & jcs               ,&
      & jce               ,&
      & kbdim             ,&
      & klev
    ! in
    REAL(wp), INTENT(in) :: &
      & pp_hl(kbdim,klev+1),&
      & pp_fl(kbdim,klev)  ,&
      & tk_fl(kbdim,klev)  ,&
      & tk_sfc(kbdim)

    !out
    REAL(wp), INTENT(inout) :: &
      & pp_sfc (kbdim)        ,&
      & tk_hl  (kbdim,klev+1)

    ! local counters
    INTEGER              :: jk, jl
    !
    !$ACC DATA PRESENT(pp_hl, tk_fl, pp_fl, tk_sfc, pp_sfc, tk_hl)
    !
    ! 1.0 calculate variable input parameters (location and state variables)
    ! --------------------------------
    !
    ! --- Pressure (surface and distance between half levels)
    !
    !$ACC KERNELS DEFAULT(PRESENT) ASYNC(1)
    pp_sfc(jcs:jce)   = pp_hl(jcs:jce,klev+1)
    !$ACC END KERNELS
    !
    ! --- temperature at half levels
    !
    !$ACC PARALLEL LOOP DEFAULT(PRESENT) GANG VECTOR COLLAPSE(2) ASYNC(1)
    DO jk=2,klev
      DO jl = jcs, jce
        tk_hl(jl,jk) = (tk_fl(jl,jk-1)*pp_fl(jl,jk-1)*( pp_fl(jl,jk)          &
             & - pp_hl(jl,jk) ) + tk_fl(jl,jk)*pp_fl(jl,jk)*( pp_hl(jl,jk)    &
             & - pp_fl(jl,jk-1))) /(pp_hl(jl,jk)*(pp_fl(jl,jk) -pp_fl(jl,jk-1)))
      END DO
    END DO
    !$ACC END PARALLEL LOOP

    !$ACC KERNELS DEFAULT(PRESENT) ASYNC(1)
    tk_hl(jcs:jce,klev+1) = tk_sfc(jcs:jce)
    !$ACC END KERNELS

    !$ACC PARALLEL LOOP DEFAULT(PRESENT) GANG VECTOR ASYNC(1)
    DO jl = jcs, jce
      tk_hl(jl,1)      = tk_fl(jl,1)-pp_fl(jl,1)*(tk_fl(jl,1) - tk_hl(jl,2))  &
            &             / (pp_fl(jl,1)-pp_hl(jl,2))
    END DO
    !$ACC END PARALLEL LOOP

    !$ACC END DATA
  END SUBROUTINE calculate_temperature_pressure
  !-------------------------------------------------------------------

  END MODULE mo_rte_rrtmgp_radiation
