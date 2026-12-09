! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Subroutine interface_aes_rad calls the radiative transfer scheme.

!----------------------------
#include "omp_definitions.inc"
!----------------------------

MODULE mo_interface_aes_rad

  USE mo_kind,                 ONLY: wp
  USE mtime,                   ONLY: t_datetime => datetime, OPERATOR(<=), OPERATOR(>)

  USE mo_aes_phy_dims,         ONLY: aes_phy_dims
  USE mo_aes_phy_config,       ONLY: aes_phy_tc
  USE mo_aes_rad_config,       ONLY: aes_rad_config
  USE mo_aes_phy_memory,       ONLY: t_aes_phy_field, prm_field
  USE mo_snow_ice_reff,        ONLY: ice_reff_moss, ice_x
  USE mo_run_config,           ONLY: iqi
  USE mo_aes_graupel,          ONLY: ice_number

  USE mo_rte_rrtmgp_radiation, ONLY: rte_rrtmgp_radiation

  USE mo_timer,                ONLY: ltimer, timer_start, timer_stop, timer_rad

  IMPLICIT NONE
  PRIVATE
  PUBLIC :: interface_aes_rad

CONTAINS

  SUBROUTINE interface_aes_rad(jg, jb, jcs, jce)

    INTEGER, INTENT(in)     :: jg, jb, jcs, jce

    ! Pointers
    !
    TYPE(t_aes_phy_field), POINTER :: field

    ! Local variables
    !
    INTEGER  :: ntracer
    INTEGER  :: nlev
    INTEGER  :: nproma
    !
    TYPE(t_datetime), POINTER :: datetime
    LOGICAL  :: is_in_sd_ed_interval
    LOGICAL  :: is_active
    !
    INTEGER :: i1, i2, i3
    LOGICAL :: loland(aes_phy_dims(jg)%nproma)
    LOGICAL :: loglac(aes_phy_dims(jg)%nproma)
    !
    ! temp variable since non-contiguous slicing is not supported in OpenACC
    REAL(wp):: qtrc_phy(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev,aes_phy_dims(jg)%ntracer)
    !
    REAL(wp) :: rldcs_rt(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev+1)
    REAL(wp) :: rlucs_rt(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev+1)
    REAL(wp) :: rsdcs_rt(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev+1)
    REAL(wp) :: rsucs_rt(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev+1)
    !
    REAL(wp) :: rld_rt(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev+1)
    REAL(wp) :: rlu_rt(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev+1)
    REAL(wp) :: rsd_rt(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev+1)
    REAL(wp) :: rsu_rt(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev+1)
    !
    REAL(wp) :: q_rlw(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev)
    REAL(wp) :: q_rsw(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev)
    !
    REAL(wp) :: aer_aod_533 (aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev)
    REAL(wp) :: aer_ssa_533 (aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev)
    REAL(wp) :: aer_asy_533 (aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev)
    REAL(wp) :: aer_aod_2325(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev)
    REAL(wp) :: aer_ssa_2325(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev)
    REAL(wp) :: aer_asy_2325(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev)
    REAL(wp) :: aer_aod_9731(aes_phy_dims(jg)%nproma,aes_phy_dims(jg)%nlev)

    IF (ltimer) CALL timer_start(timer_rad)

    ntracer = aes_phy_dims(jg)%ntracer
    nlev    = aes_phy_dims(jg)%nlev
    nproma  = aes_phy_dims(jg)%nproma

    datetime             => aes_phy_tc(jg)%datetime
    is_in_sd_ed_interval =  aes_phy_tc(jg)%is_in_sd_ed_interval_rad
    is_active            =  aes_phy_tc(jg)%is_active_rad

    ! associate pointers
    field => prm_field(jg)

    IF ( is_in_sd_ed_interval ) THEN
        !
        IF ( is_active ) THEN
          !
          !DA TODO: remove derived % after merging with mc8
          !$ACC DATA PRESENT(field, field%ts_rad, field%sftlf, field%sftgif) &
          !$ACC   PRESENT(field%qtrc_phy) & ! ACCWA (nvhpc on levante): to prevent illegal address during kernel execution
          !$ACC   CREATE(loland, loglac, qtrc_phy) &
          !$ACC   CREATE(rldcs_rt, rlucs_rt, rsdcs_rt, rsucs_rt) &
          !$ACC   CREATE(rld_rt, rlu_rt, rsd_rt, rsu_rt) &
          !$ACC   CREATE(q_rlw, q_rsw) &
          !$ACC   CREATE(aer_aod_533, aer_ssa_533, aer_asy_533) &
          !$ACC   CREATE(aer_aod_2325, aer_ssa_2325, aer_asy_2325) &
          !$ACC   CREATE(aer_aod_9731)
          !
          !$ACC PARALLEL LOOP DEFAULT(PRESENT) GANG(STATIC: 1) VECTOR COLLAPSE(3) ASYNC(1)
          DO i3=1,SIZE(qtrc_phy,3)
            DO i2=1,SIZE(qtrc_phy,2)
              DO i1=1,SIZE(qtrc_phy,1)
                qtrc_phy(i1,i2,i3) = field%qtrc_phy(i1,i2,jb,i3)
              END DO
            END DO
          END DO
          !$ACC END PARALLEL LOOP
          !
          !$ACC PARALLEL LOOP DEFAULT(PRESENT) GANG(STATIC: 1) VECTOR ASYNC(1)
          DO i1=1,SIZE(loland,1)
            loland(i1) = field% sftlf (i1,jb) > 0._wp
            loglac(i1) = field% sftgif(i1,jb) > 0._wp
          END DO
          !$ACC END PARALLEL LOOP
          !
          !$ACC PARALLEL LOOP GANG VECTOR COLLAPSE(2) DEFAULT(PRESENT) ASYNC(1)
          DO i2=1,nlev
            DO i1=jcs,jce
               !calculate reff of ice here (further down, the variables are per m^2 instead of m^3)
               !diagnose cloud ice number concentration first
               field%acinc(i1,i2,jb) = ice_number(field%ta(i1,i2,jb), field%rho(i1,i2,jb)) * field%rho(i1,i2,jb)
               field%x_ice(i1,i2,jb) = ice_x(field%ta(i1,i2,jb), field%rho(i1,i2,jb), field%qtrc_phy(i1,i2,jb,iqi))
               field%reff_ice(i1,i2,jb) = ice_reff_moss(field%ta(i1,i2,jb), field%rho(i1,i2,jb), field%qtrc_phy(i1,i2,jb,iqi))
            END DO
          END DO
          !$ACC END PARALLEL LOOP
          !
          CALL rte_rrtmgp_radiation(                        &
              jg, jb, jcs, jce, nproma, nlev, ntracer,      &
              & loland         = loland                    ,&!< in  land-sea mask. (logical)
              & loglac         = loglac                    ,&!< in  glacier mask (logical)
              & this_datetime  = datetime                  ,&!< in  actual time step
              & pcos_mu0       = field%cosmu0(:,jb)        ,&!< in  solar zenith angle
              & alb_vis_dir    = field%albvisdir(:,jb)     ,&!< in  surface albedo for visible range, direct
              & alb_nir_dir    = field%albnirdir(:,jb)     ,&!< in  surface albedo for near IR range, direct
              & alb_vis_dif    = field%albvisdif(:,jb)     ,&!< in  surface albedo for visible range, diffuse
              & alb_nir_dif    = field%albnirdif(:,jb)     ,&!< in  surface albedo for near IR range, diffuse
              & emissivity     = field%emissivity(:,jb)    ,&!< in  surface longwave emissivity
              & tk_sfc         = field%ts_rad(:,jb)        ,&!< in  grid box mean surface temperature
              & zf             = field%zf(:,:,jb)          ,&!< in  geometric height at full level      [m]
              & zh             = field%zh(:,:,jb)          ,&!< in  geometric height at half level      [m]
              & dz             = field%dz(:,:,jb)          ,&!< in  geometric height thickness of layer [m]
              & pp_hl          = field%phalf(:,:,jb)       ,&!< in  pressure at half levels at t-dt [Pa]
              & pp_fl          = field%pfull(:,:,jb)       ,&!< in  pressure at full levels at t-dt [Pa]
              & lts            = field%lts(:,jb)           ,&!< out lower troposheric stability  [K]
              & cinhoml        = field%cinhoml(:,jb)       ,&!< out cloud liquid water inhomogeneity
              & tk_fl          = field%ta(:,:,jb)          ,&!< in  tk_fl  = temperature at full level at t-dt
              & xm_air         = field%mair(:,:,jb)        ,&!< in  air mass in layer [kg/m2]
              & xq_trc         = qtrc_phy                  ,&!< in  tracer  mass fraction [kg/kg]
              & xv_ozn         = field%o3(:,:,jb)          ,&!< out ozone volume mixing ratio [mol/mol]
              !
              & reff_ice       = field%reff_ice(:,:,jb)    ,&!< in   effective radius of cloud ice [m]
              & cdnc           = field% acdnc(:,:,jb)      ,&!< in   cloud droplet number conc
              !
              & lw_dnw_clr     =       rldcs_rt            ,&!< out  Clear-sky net longwave  at all levels
              & lw_upw_clr     =       rlucs_rt            ,&!< out  Clear-sky net longwave  at all levels
              & sw_dnw_clr     =       rsdcs_rt            ,&!< out  Clear-sky net shortwave at all levels
              & sw_upw_clr     =       rsucs_rt            ,&!< out  Clear-sky net shortwave at all levels
              !
              & lw_dnw         =       rld_rt              ,&!< out  All-sky net longwave  at all levels
              & lw_upw         =       rlu_rt              ,&!< out  All-sky net longwave  at all levels
              & sw_dnw         =       rsd_rt              ,&!< out  All-sky net shortwave at all levels
              & sw_upw         =       rsu_rt              ,&!< out  All-sky net shortwave at all levels
              !
              & q_rlw          =       q_rlw               ,&!< out  ALL-sky longwave  heating at all full levels
              & q_rsw          =       q_rsw               ,&!< out  ALL-sky shortwave heating at all full levels
              & q_rad          = field%q_rad(:,:,jb)       ,&!< out  ALL-sky radiative heating at all full levels
              !
              & lw_up_toa      = field%rlut(:,jb)          ,&!< out  all-sky upward   longwave flux at top of atmosphere
              & lw_nt_toa      = field%rlnt(:,jb)          ,&!< out  all-sky net      longwave flux at top of atmosphere
              & lw_dn_sfc      = field%rlds(:,jb)          ,&!< out  all-sky downward longwave flux at surface
              & lw_up_sfc      = field%rlus(:,jb)          ,&!< out  all-sky upward   longwave flux at surface
              & lw_nt_sfc      = field%rlns(:,jb)          ,&!< out  all-sky net      longwave flux at surface
              !
              & lw_up_toa_clr  = field%rlutcs(:,jb)        ,&!< out  clear-sky upward   longwave flux at top of atmosphere
              & lw_nt_toa_clr  = field%rlntcs(:,jb)        ,&!< out  clear-sky net      longwave flux at top of atmosphere
              & lw_dn_sfc_clr  = field%rldscs(:,jb)        ,&!< out  clear-sky downward longwave flux at surface
              & lw_nt_sfc_clr  = field%rlnscs(:,jb)        ,&!< out  clear-sky net      longwave flux at surface
              !
              & sw_dn_toa      = field%rsdt(:,jb)          ,&!< out  all-sky downward shortwave flux at top of atmosphere
              & sw_up_toa      = field%rsut(:,jb)          ,&!< out  all-sky upward   shortwave flux at top of atmosphere
              & sw_nt_toa      = field%rsnt(:,jb)          ,&!< out  all-sky net      shortwave flux at top of atmosphere
              & sw_dn_sfc      = field%rsds(:,jb)          ,&!< out  all-sky downward shortwave flux at surface
              & sw_up_sfc      = field%rsus(:,jb)          ,&!< out  all-sky upward   shortwave flux at surface
              & sw_nt_sfc      = field%rsns(:,jb)          ,&!< out  all-sky net      shortwave flux at surface
              !
              & sw_up_toa_clr  = field%rsutcs(:,jb)        ,&!< out  clear-sky upward   shortwave flux at top of atmosphere
              & sw_nt_toa_clr  = field%rsntcs(:,jb)        ,&!< out  clear-sky net      shortwave flux at top of atmosphere
              & sw_dn_sfc_clr  = field%rsdscs(:,jb)        ,&!< out  clear-sky downward shortwave flux at surface
              & sw_up_sfc_clr  = field%rsuscs(:,jb)        ,&!< out  clear-sky upward   shortwave flux at surface
              & sw_nt_sfc_clr  = field%rsnscs(:,jb)        ,&!< out  clear-sky net      shortwave flux at surface
              !
              & vis_dn_dir_sfc = field%rvds_dir(:,jb)      ,&!< out  all-sky downward direct visible radiation at surface
              & par_dn_dir_sfc = field%rpds_dir(:,jb)      ,&!< out  all-sky downward direct PAR     radiation at surface
              & nir_dn_dir_sfc = field%rnds_dir(:,jb)      ,&!< out  all-sky downward direct near-IR radiation at surface
              & vis_dn_dff_sfc = field%rvds_dif(:,jb)      ,&!< out  all-sky downward diffuse visible radiation at surface
              & par_dn_dff_sfc = field%rpds_dif(:,jb)      ,&!< out  all-sky downward diffuse PAR     radiation at surface
              & nir_dn_dff_sfc = field%rnds_dif(:,jb)      ,&!< out  all-sky downward diffuse near-IR radiation at surface
              & vis_up_sfc     = field%rvus    (:,jb)      ,&!< out  all-sky upward visible radiation at surface
              & par_up_sfc     = field%rpus    (:,jb)      ,&!< out  all-sky upward PAR     radiation at surfac
              & nir_up_sfc     = field%rnus    (:,jb)      ,&!< out  all-sky upward near-IR radiation at surface
              !
              & aer_aod_533    =       aer_aod_533         ,&!< out  aerosol optical density at 533 nm
              & aer_ssa_533    =       aer_ssa_533         ,&!< out  single scattering albedo at 533 nm
              & aer_asy_533    =       aer_asy_533         ,&!< out  asymmetrie factor at 533 nm
              & aer_aod_2325   =       aer_aod_2325        ,&!< out  aerosol optical density at 2325 nm
              & aer_ssa_2325   =       aer_ssa_2325        ,&!< out  single scattering albedo at 2325 nm
              & aer_asy_2325   =       aer_asy_2325        ,&!< out  asymmetrie factor at 2325 nm
              & aer_aod_9731   =       aer_aod_9731         &!< out  aerosol optical density at 9731
              & )
          !
          !
          !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
          !
          ! copy local profiles to the related global fields if the global field pointers are associated
          !
          IF (ASSOCIATED(field%rldcs_rt)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev+1
              DO i1 = jcs, jce
                field%rldcs_rt(i1,i2,jb) = rldcs_rt(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%rlucs_rt)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev+1
              DO i1 = jcs, jce
                field%rlucs_rt(i1,i2,jb) = rlucs_rt(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%rsdcs_rt)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev+1
              DO i1 = jcs, jce
                field%rsdcs_rt(i1,i2,jb) = rsdcs_rt(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%rsucs_rt)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev+1
              DO i1 = jcs, jce
                field%rsucs_rt(i1,i2,jb) = rsucs_rt(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%rld_rt)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev+1
              DO i1 = jcs, jce
                field%rld_rt(i1,i2,jb) = rld_rt(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%rlu_rt)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev+1
              DO i1 = jcs, jce
                field%rlu_rt(i1,i2,jb) = rlu_rt(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%rsd_rt)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev+1
              DO i1 = jcs, jce
                field%rsd_rt(i1,i2,jb) = rsd_rt(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%rsu_rt)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev+1
              DO i1 = jcs, jce
                field%rsu_rt(i1,i2,jb) = rsu_rt(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field% q_rlw)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev
              DO i1 = jcs, jce
                field% q_rlw(i1,i2,jb) = q_rlw(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field% q_rsw)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev
              DO i1 = jcs, jce
                field% q_rsw(i1,i2,jb) = q_rsw(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%aer_aod_533)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev
              DO i1 = jcs, jce
                field%aer_aod_533(i1,i2,jb) = aer_aod_533(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%aer_ssa_533)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev
              DO i1 = jcs, jce
                field%aer_ssa_533(i1,i2,jb) = aer_ssa_533(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%aer_asy_533)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev
              DO i1 = jcs, jce
                field%aer_asy_533(i1,i2,jb) = aer_asy_533(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%aer_aod_2325)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev
              DO i1 = jcs, jce
                field%aer_aod_2325(i1,i2,jb) = aer_aod_2325(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%aer_ssa_2325)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev
              DO i1 = jcs, jce
                field%aer_ssa_2325(i1,i2,jb) = aer_ssa_2325(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%aer_asy_2325)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev
              DO i1 = jcs, jce
                field%aer_asy_2325(i1,i2,jb) = aer_asy_2325(i1,i2)
              END DO
            END DO
          END IF
          !
          IF (ASSOCIATED(field%aer_aod_9731)) THEN
            !$ACC LOOP GANG(STATIC: 1) VECTOR COLLAPSE(2)
            DO i2 = 1, nlev
              DO i1 = jcs, jce
                field%aer_aod_9731(i1,i2,jb) = aer_aod_9731(i1,i2)
              END DO
            END DO
          END IF
          !
          ! compute vertically integrated heating if the global field pointers are associated
          !
          IF (ASSOCIATED(field% q_rlw_vi)) THEN
            !$ACC LOOP GANG VECTOR
            DO i1 = jcs, jce
              field% q_rlw_vi(i1,jb) = SUM(q_rlw(i1,:))
            END DO
          END IF
          !
          IF (ASSOCIATED(field% q_rsw_vi)) THEN
            !$ACC LOOP GANG VECTOR
            DO i1 = jcs, jce
              field% q_rsw_vi(i1,jb) = SUM(q_rsw(i1,:))
            END DO
          END IF
          !
          IF (ASSOCIATED(field% q_rad_vi)) THEN
            !$ACC LOOP GANG VECTOR
            DO i1 = jcs, jce
              field% q_rad_vi(i1, jb) = SUM(field%q_rad(i1,:,jb))
            END DO
          END IF
          !
          !
          ! store longwave upward flux at the surface separately,
          ! which is needed for computing q_rlw_impl in interface_aes_tmx/vdf
          !$ACC LOOP GANG VECTOR
          DO i1 = jcs, jce
            field% rlus_rt(i1,jb) = field%rlus(i1,jb)
          END DO
          !
          !$ACC END PARALLEL
          !
          !$ACC WAIT(1)
          !$ACC END DATA
          !
        END IF
          !
       ELSE
          !
          !$ACC KERNELS DEFAULT(PRESENT) ASYNC(1)
          IF (ASSOCIATED(field%rldcs_rt)) field%rldcs_rt(:,:,jb) = 0.0_wp !< out  Clear-sky downward longwave  at all levels
          IF (ASSOCIATED(field%rlucs_rt)) field%rlucs_rt(:,:,jb) = 0.0_wp !< out  Clear-sky upward   longwave  at all levels
          IF (ASSOCIATED(field%rsdcs_rt)) field%rsdcs_rt(:,:,jb) = 0.0_wp !< out  Clear-sky downward shortwave at all levels
          IF (ASSOCIATED(field%rsucs_rt)) field%rsucs_rt(:,:,jb) = 0.0_wp !< out  Clear-sky upward   shortwave at all levels
          !
          IF (ASSOCIATED(field%rld_rt))   field%rld_rt(:,:,jb)   = 0.0_wp !< out  All-sky downward longwave  at all levels
          IF (ASSOCIATED(field%rlu_rt))   field%rlu_rt(:,:,jb)   = 0.0_wp !< out  All-sky upward   longwave  at all levels
          IF (ASSOCIATED(field%rsd_rt))   field%rsd_rt(:,:,jb)   = 0.0_wp !< out  All-sky downward shortwave at all levels
          IF (ASSOCIATED(field%rsu_rt))   field%rsu_rt(:,:,jb)   = 0.0_wp !< out  All-sky upward   shortwave at all levels
          !
          IF (ASSOCIATED(field%q_rlw))    field%q_rlw(:,:,jb)    = 0.0_wp !< out All-sky longwave  heating at all full levels
          IF (ASSOCIATED(field%q_rsw))    field%q_rsw(:,:,jb)    = 0.0_wp !< out All-sky shortwave heating at all full levels
          field%q_rad(:,:,jb)                                    = 0.0_wp !< out All-sky radiative heating at all full levels
          !
          IF (ASSOCIATED(field%q_rlw_vi)) field%q_rlw_vi(:,jb)   = 0.0_wp
          IF (ASSOCIATED(field%q_rsw_vi)) field%q_rsw_vi(:,jb)   = 0.0_wp
          IF (ASSOCIATED(field%q_rad_vi)) field%q_rad_vi(:,jb)   = 0.0_wp
          !
          field%rlus_rt(:,jb)  = 0.0_wp !< all-sky upward   longwave flux at surface, copy keeping the original value
          !
          field%rlut(:,jb)     = 0.0_wp !< all-sky upward   longwave flux at top of atmosphere
          field%rlnt(:,jb)     = 0.0_wp !< all-sky net      longwave flux at top of atmosphere
          field%rlds(:,jb)     = 0.0_wp !< all-sky downward longwave flux at surface
          field%rlus(:,jb)     = 0.0_wp !< all-sky upward   longwave flux at surface
          field%rlns(:,jb)     = 0.0_wp !< all-sky net      longwave flux at surface
          !
          field%rlutcs(:,jb)   = 0.0_wp !< clear-sky upward   longwave flux at top of atmosphere
          field%rlntcs(:,jb)   = 0.0_wp !< clear-sky net      longwave flux at top of atmosphere
          field%rldscs(:,jb)   = 0.0_wp !< clear-sky downward longwave flux at surface
          field%rlnscs(:,jb)   = 0.0_wp !< clear-sky net      longwave flux at surface
          !
          field%rsdt(:,jb)     = 0.0_wp !< all-sky downward shortwave flux at top of atmosphere
          field%rsut(:,jb)     = 0.0_wp !< all-sky upward   shortwave flux at top of atmosphere
          field%rsnt(:,jb)     = 0.0_wp !< all-sky net      shortwave flux at top of atmosphere
          field%rsds(:,jb)     = 0.0_wp !< all-sky downward shortwave flux at surface
          field%rsus(:,jb)     = 0.0_wp !< all-sky upward   shortwave flux at surface
          field%rsns(:,jb)     = 0.0_wp !< all-sky net      shortwave flux at surface
          !
          field%rsutcs(:,jb)   = 0.0_wp !< clear-sky upward   shortwave flux at top of atmosphere
          field%rsntcs(:,jb)   = 0.0_wp !< clear-sky net      shortwave flux at top of atmosphere
          field%rsdscs(:,jb)   = 0.0_wp !< clear-sky downward shortwave flux at surface
          field%rsuscs(:,jb)   = 0.0_wp !< clear-sky upward   shortwave flux at surface
          field%rsnscs(:,jb)   = 0.0_wp !< clear-sky net      shortwave flux at surface
          !
          field%rvds_dir(:,jb) = 0.0_wp !< all-sky downward direct visible radiation at surface
          field%rpds_dir(:,jb) = 0.0_wp !< all-sky downward direct PAR     radiation at surface
          field%rnds_dir(:,jb) = 0.0_wp !< all-sky downward direct near-IR radiation at surface
          field%rvds_dif(:,jb) = 0.0_wp !< all-sky downward diffuse visible radiation at surface
          field%rpds_dif(:,jb) = 0.0_wp !< all-sky downward diffuse PAR     radiation at surface
          field%rnds_dif(:,jb) = 0.0_wp !< all-sky downward diffuse near-IR radiation at surface
          field%rvus    (:,jb) = 0.0_wp !< all-sky upward visible radiation at surface
          field%rpus    (:,jb) = 0.0_wp !< all-sky upward PAR     radiation at surfac
          field%rnus    (:,jb) = 0.0_wp !< all-sky upward near-IR radiation at surface
          !
          field%aclcov(:,jb)   = 0.0_wp !< out  total cloud cover
          !$ACC END KERNELS
          !
       END IF

     IF (ltimer) CALL timer_stop(timer_rad)

  END SUBROUTINE interface_aes_rad

END MODULE mo_interface_aes_rad
