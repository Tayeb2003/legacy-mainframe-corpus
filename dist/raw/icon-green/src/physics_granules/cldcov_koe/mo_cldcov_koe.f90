! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!
! ---------------------------------------------------------------
! Computation of cloud cover and grid mean cloud liquid water and cloud ice.
! This routine takes information from turbulence, convection and grid-scale
! to produce cloud properties used in radiation (and microphysics).
!
! The cldcov_koe scheme diagnoses the fraction of each grid box covered
! by cloud and the partitioning of total water into vapour, cloud liquid
! and cloud ice. It combines a subgrid statistical closure driven by the
! turbulent saturation-deficit variance and contributions from
! convective detrainment. It adds a stratocumulus parameterization controlled
! by lower-tropospheric stability, an in-cloud representation based on
! the fractional standard deviation (FSD) of in-cloud water (called in nwp_cldcov),
! and the dusty cirrus description.
!
! Further information at:
! https://docs.icon-model.org/documentation/atmosphere/atmosphere.html
!     -> Cloud Cover KOE Scheme
!
! Possible future options
! - simple diagnostic (from turbulence, convection and grid scale)
! - prognostic total water variance AND prognostic ice
!
! The cloud cover koe scheme (cldcov_koe) is separated from ICON
! as a granule. Detailed information at:
! https://docs.icon-model.org/contribute/guidelines/contribution_guidelines.html
!     -> ICON Granules - Structure and Components
!
! Structure of the Granule:
!           mo_nwp_cldcov_interface
!           mo_nwp_cldcov_koe_driver
!           mo_cldcov_koe_public
! --------> mo_cldcov_koe <------- This Module
!           mo_cldcov_koe_types
!----------------------------------------------------------------

!----------------------------
#ifndef GRANULE_STANDALONE
#include "consistent_fma.inc"
#endif
!----------------------------

MODULE mo_cldcov_koe

  ! common granule infrastructure
  USE mo_granules_kind,      ONLY: wp, vp, i4
  USE mo_granules_phys,      ONLY: rv, &               !< Rv
      &                            tmelt, &            !< melting temperature of ice/snow
      &                            grav, &             !< gravitational acceleration
      &                            alv, cvd, &         !< lh_v, cv_d
      &                            fgew, fgee, fgqs, & !< saturation vapour pressure
      &                            dqsdt               !<
  ! granule internal
  USE mo_cldcov_koe_types,      ONLY: t_cldcov_koe_input

  IMPLICIT NONE

  PRIVATE

  PUBLIC :: cldcov_koe_init, cldcov_koe

CONTAINS

  SUBROUTINE cldcov_koe_init(koe_input, koe_intern,first_init)
    TYPE(t_cldcov_koe_input), INTENT(IN) :: koe_input
    TYPE(t_cldcov_koe_input), INTENT(INOUT) :: koe_intern
    LOGICAL, INTENT(IN) :: first_init
    IF (first_init) THEN
      koe_intern = koe_input
    ELSE ! Update configuration at runtime for ensemble perturbations
      koe_intern%tune_box_liq     = koe_input%tune_box_liq
      koe_intern%tune_box_liq_asy = koe_input%tune_box_liq_asy
      koe_intern%tune_thicklayfac = koe_input%tune_thicklayfac
    END IF
  END SUBROUTINE cldcov_koe_init


  SUBROUTINE cldcov_koe(                  &
      & kidia, kfdia, klon, kstart, klev, & !< in:    dimensions (turn off physics above kstart)
      & koe_config, linit, dtime,         & !< in:    configure state, init flag, calling frequency
      & tt,                               & !< in:    temperature (main levels)
      & pp,                               & !< in:    pressure (")
      & pgeo, deltaz,                     & !< in:    geopotential above ground, layer thickness
      & rho,                              & !< in:    density
      & rcld,                             & !< inout: standard deviation of saturation deficit
      & cloud_num,                        & !< in:    2d cloud droplet number
      & ktype,                            & !< in:    convection: bottom, top, type
      & fac_ccqc,                         & !< in:    EPS perturbation factor for CLC-QC relationship
      & pmfude_rate,                      & !< in:    convection: updraft detrainment rate
      & plu,                              & !< in:    convection: updraft condensate
      & pcore,                            & !< in:    convection: updraft core fraction
      & peis,                             & !< in:    estimated inversion strength
      & rhoc_tend,                        & !< in:    convective rhoc tendency
      & kcinv,                            & !< in:    inversion height index
      & tfac,                             & !< in:    ratio liquid/(liquid+ice)
      & qv, qc, qi, qs, qc_sgs,           & !< inout: prognostic cloud variables
      & qni,                              & !< in:    prognostic cloud ice number
      & lacc,                             & !< in:    parameter to prevent openacc during init
      & ttend_clcov,                      & !< out:   temperature tendency due to sgs condensation
      & cc_tot, qv_tot, qc_tot, qi_tot,   & !< out:   cloud output diagnostic
      & lstratocumulus, qx_conv)            !< out:   output for fsd calculation

    !! Subroutine arguments:
    !! --------------------

    INTEGER(KIND=i4), INTENT(IN) ::  &
        & kidia,  &                                    !< horizontal start index
        & kfdia,  &                                    !< horizontal end   index
        & klon,   &                                    !< horizontal dimension
        & kstart, &                                    !< vertical start index (turn off physics above)
        & klev                                         !< vertical dimension

    LOGICAL,  INTENT(IN) :: linit                      !< init flag
    REAL(wp), INTENT(IN) :: dtime                      !< calling frequency

    TYPE(t_cldcov_koe_input), INTENT(IN) :: koe_config !< configure state

    REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) ::  &
        & pp,     &                                    !< full pressure                (  Pa )
        & pgeo,   &                                    !< geopotential (above ground)  (m2/s2)
        & deltaz, &                                    !< layer thickness              (m)
        & rho                                          !< density                      (kg/m3)

    REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) ::  &
        & tt, &                                        !< temperature                  (  K  )
        & qv, &                                        !< specific water vapor content (kg/kg)
        & qc, &                                        !< specific cloud water content (kg/kg)
        & qi, &                                        !< specific cloud ice   content (kg/kg)
        & qs                                           !< specific snow        content (kg/kg)

    REAL(KIND=wp), DIMENSION(:), INTENT(IN) ::  &
        & cloud_num, &                                 !< cloud droplet number
        & fac_ccqc                                     !< EPS perturbation factor for CLC-QC relationship

    REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) ::  &
        & qni                                          !< specific cloud ice number    ( 1/kg)

    REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) ::  &
        & rcld                                         !< standard deviation of saturation deficit

    REAL(KIND=vp), DIMENSION(:,:), INTENT(INOUT) ::  &
        & qc_sgs                                       !< turbulent sub-grid scale QC  (kg/kg)

    INTEGER(KIND=i4), DIMENSION(:), INTENT(IN) ::  &
        & ktype                                        !< convection type

    REAL(KIND=wp), DIMENSION(:), INTENT(IN) ::  &
        & peis                                         !< estimated inversion strength

    INTEGER, DIMENSION(:), INTENT(IN) ::  &
        & kcinv                                        !< inversion height index

    REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) ::  &
        & pmfude_rate, &                               !< convective updraft detrainment rate (kg/(m3*s))
        & plu,         &                               !< updraft condensate                  (kg/kg)
        & pcore,       &                               !< updraft core fraction               (0-1)
        & rhoc_tend                                    !< convective rho_c tendency           (kg/(m3*s))

    LOGICAL, OPTIONAL, INTENT(IN) :: lacc              !< parameter to prevent openacc during init

    REAL(KIND=vp), DIMENSION(:,:), INTENT(INOUT) ::   &
        & ttend_clcov                                  !< temperature tendency due to sgs condensation

    REAL(KIND=wp), DIMENSION(:,:), INTENT(IN), TARGET :: &
        & tfac                                         !< ratio liquid/(liquid+ice) used in convection

    REAL(KIND=wp), DIMENSION(:,:), INTENT(INOUT) ::   &
        & cc_tot, &                                    !< cloud cover diagnostic
        & qv_tot, &                                    !< specific water vapor content diagnostic       (kg/kg)
        & qc_tot, &                                    !< specific cloud water content diagnostic       (kg/kg)
        & qi_tot                                       !< specific cloud ice   content diagnostic       (kg/kg)

    LOGICAL, DIMENSION(:),  INTENT(INOUT), OPTIONAL :: &
        & lstratocumulus                               !< Stratocumulus index (output)

    REAL(KIND=wp), DIMENSION(:,:), INTENT(INOUT), OPTIONAL :: &
        & qx_conv                                      !< fraction of detrained condensate

    !! Local variables:
    !! ----------------
    ! Config parameters
    LOGICAL :: lsgs_cond             !< subgrid-scale condensation
    LOGICAL :: l_addsnow             !< Include snow clouds
    LOGICAL :: loutput_strato        !< provide stratocumulus index output
    LOGICAL :: loutput_qnx           !< provide detrained partiction output
    ! low cloud cover modification used for more U-shaped low cloud cover
    INTEGER :: itype_icecloud_diag   !< Options for ice clouds in cloud cover scheme

    ! tuning parameters
    REAL(wp) :: tune_box_liq_sfc_fac !< tuning factor for near-surface reduction of liquid box width
    REAL(wp) :: tune_box_liq         !< Box width for liquid clouds assumed in the cloud cover scheme
    REAL(wp) :: tune_box_liq_asy     !< Asymmetry factor liquid cloud parameterization
    REAL(wp) :: tune_thicklayfac     !< Factor for increasing the box width in case of thick model layers
    REAL(wp) :: tune_sgsclifac       !< Scaling factor for subgrid-scale contribution to diagnosed cloud ice
    INTEGER :: icpl_turb_clc         !< Mode of coupling between turbulence and cloud cover (1: strong dependency, 2: weak dependency)
    REAL(wp) :: allow_overcast       !< Tuning factor for steeper dependence CLC(RH)
    REAL(wp) :: tune_sc_eis          !< [K] critical threshold for lower tropospheric stability
    REAL(wp) :: tune_sc_invmin       !< [m] minimum inversion height used to define region with enhanced stratocumulus cloud cover
    REAL(wp) :: tune_sc_invmax       !< [m] maximum inversion height used to define region with enhanced stratocumulus cloud cover
    REAL(wp) :: tune_box_ice         !< Box width for ice clouds assumed in the cloud cover scheme
    REAL(wp) :: tune_cu_alfa         !< scaling factor for low cloud cover modification used for more U-shaped low cloud cover
    REAL(wp) :: tune_cu_cdnc         !< threshold cloud droplet number concentration for
    REAL(wp) :: zcldlim              !< threshold of cloud water/ice for cloud cover  (kg/kg)
    ! parameters for ensemble perturbations
    REAL(wp) :: box_liq_sv
    REAL(wp) :: thicklayfac_sv
    REAL(wp) :: box_liq_asy_sv

    LOGICAL, PARAMETER :: luse_core=.FALSE.

    INTEGER(KIND=i4) :: &
        & jl, jk, jkp1

    REAL(KIND=wp), DIMENSION(klon,klev) :: &
        & cc_turb, qc_turb, qi_turb, &
        & cc_conv, qc_conv, qi_conv, &
        & cc_turb_liq, cc_turb_ice

    REAL(KIND=wp), DIMENSION(klon) ::  &
        & zsc_top

    REAL(KIND=wp) :: &
        & deltaq, qisat_grid, zdeltaq, zrcld, thicklay_fac, satdef_fac, rhcrit_sgsice, &
        & vap_pres, zaux, zqisat_m50, zqisat_m25, qi_mod, par1, qcc, box_liq_asy, fac_aux, fac_sfc, &
        & rcld_asyfac, dq1, dq2, dq3, tfmax, sc_exp, box_ice

    REAL(KIND=wp), DIMENSION(klon,klev) :: &
        zqlsat, zqisat, zagl_lim, zdqlsat_dT

    REAL(KIND=wp), DIMENSION(klon) :: zaux_sc, exp_lim(klon)

    LOGICAL, DIMENSION(klon) :: &
        & stratocumulus, shallowcumulus

    ! Local pointer, provides significant speedup on NEC
    REAL(wp), POINTER :: p_tfac => NULL()

    !! Local parameters:
    !! -----------------

    REAL(KIND=wp), DIMENSION(0:3) :: &
        & taudecay                ! decay time scale of convective anvils (no, deep, shallow, mid-level convection)

    REAL(KIND=wp), PARAMETER :: &
        & cc_cu_mode = 0.50_wp, & ! value of spurious mode in unmodified clc histogram over ocean
        & cc_cu_min  = 0.10_wp, & ! minimum cloud cover for low cloud droplet number concentration
        & tm40     = tmelt - 40.0_wp

    REAL(KIND=wp), PARAMETER :: grav_i = 1._wp / grav
    REAL(KIND=wp), PARAMETER :: lvocv = alv / cvd
    REAL(KIND=wp), PARAMETER :: zeps = EPSILON(1.0_wp)

    !-----------------------------------------------------------------------
    ! select separate decay time-scale for no, deep, shallow and mid-level convection
    ! note: taudecay(0)=1500 to avoid division by 0, taudecay has no impact for no convection
    taudecay = (/1500.0_wp, koe_config%tune_tau_deep, koe_config%tune_tau_shallow, koe_config%tune_tau_mid/)

    !-----------------------------------------------------------------------

    ! Extract tune variables from koe_config
    lsgs_cond            = koe_config%lsgs_cond
    l_addsnow            = koe_config%l_addsnow
    loutput_strato       = koe_config%loutput_strato
    loutput_qnx          = koe_config%loutput_qnx
    itype_icecloud_diag  = koe_config%itype_icecloud_diag
    tune_box_liq_sfc_fac = koe_config%tune_box_liq_sfc_fac
    tune_box_liq         = koe_config%tune_box_liq
    tune_box_liq_asy     = koe_config%tune_box_liq_asy
    tune_thicklayfac     = koe_config%tune_thicklayfac
    tune_sgsclifac       = koe_config%tune_sgsclifac
    icpl_turb_clc        = koe_config%icpl_turb_clc
    allow_overcast       = koe_config%allow_overcast
    tune_sc_eis          = koe_config%tune_sc_eis
    tune_sc_invmin       = koe_config%tune_sc_invmin
    tune_sc_invmax       = koe_config%tune_sc_invmax
    tune_box_ice         = koe_config%tune_box_ice
    tune_cu_alfa         = koe_config%tune_cu_alfa
    tune_cu_cdnc         = koe_config%tune_cu_cdnc
    box_liq_sv           = koe_config%box_liq_sv
    thicklayfac_sv       = koe_config%thicklayfac_sv
    box_liq_asy_sv       = koe_config%box_liq_asy_sv
    zcldlim              = koe_config%zcldlim

    !$ACC DATA &
    !$ACC   CREATE(cc_turb, qc_turb, qi_turb, cc_conv, qc_conv, qi_conv, cc_turb_liq, cc_turb_ice) &
    !$ACC   CREATE(zqlsat, zqisat, zagl_lim, zdqlsat_dT, stratocumulus, zsc_top) &
    !$ACC   CREATE(shallowcumulus, zaux_sc, p_tfac, exp_lim) &
    !$ACC   COPYIN(taudecay) &
    !$ACC   IF(lacc)

    ! saturation mixing ratio at -50 C and 200 hPa
    zqisat_m50 = fgqs(fgee(223.15_wp), 0._wp, 20000._wp)

    ! saturation mixing ratio at -25 C and 700 hPa
    zqisat_m25 = fgqs(fgee(248.15_wp), 0._wp, 70000._wp)

    IF (icpl_turb_clc == 1) THEN
      rcld_asyfac = 0._wp
    ELSE
      rcld_asyfac = 2._wp
    END IF

    ! auxiliary factors depending on ensemble perturbations in order to increase spread
    tfmax = 0.6_wp + 100._wp * (tune_thicklayfac - thicklayfac_sv)
    dq1   = 0.8_wp + 100._wp * (tune_box_liq - box_liq_sv) * (tune_box_liq_asy - box_liq_asy_sv)
    dq2   = 1._wp + 400._wp * (tune_thicklayfac - thicklayfac_sv) * (tune_box_liq_asy - box_liq_asy_sv)
    dq3   = 0.25_wp + 2500._wp * (tune_box_liq - box_liq_sv) * (tune_thicklayfac - thicklayfac_sv)

    !-----------------------------------------------------------------------
    ! Calculate water vapour saturation mixing ratios of over water
    ! and over ice (from mo_cover_cosmo.f90)
    !-----------------------------------------------------------------------

    !$ACC PARALLEL IF(lacc) DEFAULT(PRESENT) ASYNC(1)
    !$ACC LOOP SEQ
    DO jk = kstart,klev
      !$ACC LOOP GANG(STATIC: 1) VECTOR PRIVATE(vap_pres)
      DO jl = kidia,kfdia
        vap_pres = qv(jl,jk) * rho(jl,jk) * rv * tt(jl,jk)
        ! specific humidity at saturation over water (zqlsat) and ice (zqisat)
        zqlsat(jl,jk) = fgqs(fgew(tt(jl,jk)), vap_pres, pp(jl,jk))
        zqisat(jl,jk) = fgqs(fgee(tt(jl,jk)), vap_pres, pp(jl,jk))
        ! derivative of qsat_w w.r.t. temperature
        zdqlsat_dT(jl,jk) = dqsdt(tt(jl,jk), zqlsat(jl,jk))
        ! limit on box width near the surface, reaches unperturbed tune_box_liq (default 0.05) at 500 m AGL
        zagl_lim(jl,jk) = tune_box_liq_sfc_fac * box_liq_sv * (0.5_wp + 1.e-3_wp * pgeo(jl,jk) * grav_i)
      END DO
    END DO

    !-----------------------------------------------------------------------
    ! Calculate variables for stratocumulus and shallow cumulus diagnostic
    !-----------------------------------------------------------------------

    !$ACC LOOP GANG(STATIC: 1) VECTOR
    DO jl = kidia,kfdia

      zsc_top(jl) = MERGE(pgeo(jl,kcinv(jl)) * grav_i, 0._wp, kcinv(jl) < klev)

      ! For enhanced diagnostic cloud cover in stratocumulus regime, identify Sc region based on EIS criterion
      ! exceeding threshold, plus inversion height falling between a critical min/max level.
      stratocumulus(jl) =(peis(jl) > 0.75_wp * tune_sc_eis    &
          &       .AND. zsc_top(jl) > tune_sc_invmin .AND. zsc_top(jl) < tune_sc_invmax)

      ! Upper limit for exponent modification; for low inversions, a stronger modification is allowed
      exp_lim(jl) = 1._wp + MIN(0.5_wp,MAX(0._wp, (500._wp - zsc_top(jl)) / 300._wp))

      ! For modified diagnostic cloud cover in shallow cumulus regime, identify region based on ktype and
      ! EIS threshold to include boundary layer clouds that are not captured by the convection scheme
      shallowcumulus(jl) =(tune_cu_alfa > 0.0_wp .AND. cloud_num(jl) < tune_cu_cdnc .AND. .NOT.stratocumulus(jl) &
          &       .AND. (ktype(jl) == 2 .OR. ktype(jl) == 3 .OR. (peis(jl) < 0.5_wp .AND. ktype(jl) == 0)))
      zaux_sc(jl) = MERGE(MAX(MIN((tune_cu_cdnc - cloud_num(jl)) / (tune_cu_cdnc - 50e6_wp),1.0_wp),0.0_wp), &
          &       0._wp, shallowcumulus(jl))

    END DO

    ! diagnostic cloud cover

    !$ACC LOOP SEQ PRIVATE(jkp1)
    DO jk = kstart,klev
      jkp1 = MIN(jk + 1,klev)
      !$ACC LOOP GANG(STATIC: 1) VECTOR PRIVATE(thicklay_fac, zdeltaq, zrcld, deltaq, fac_sfc) &
      !$ACC   PRIVATE(box_liq_asy, par1, zaux, fac_aux, rhcrit_sgsice, p_tfac) &
      !$ACC   PRIVATE(qi_mod, qisat_grid, satdef_fac, qcc, box_ice)
      DO jl = kidia,kfdia
        ! stratiform cloud
        !  liquid cloud
        !
        ! quadratic increase of cloud cover from 0 to 1 between RH = (1 - box_liq_asy*tune_box_liq) and (1 + tune_box_liq);
        ! the box width is defined as 4*rcld (standard dev. of saturation deficit) with upper and lower limits;
        ! in addition, sub-grid scale moisture variations in the vertical are parameterized depending on vertical resolution
        ! Diagnosed cloud water is proportional to clcov**2
        !
        thicklay_fac = MIN(tfmax,MAX(0._wp,tune_thicklayfac * (deltaz(jl,jk) - 150._wp))) ! correction for thick model layers
        zdeltaq = MIN(tune_box_liq * (1._wp + 0.5_wp * thicklay_fac), zagl_lim(jl,jk)) * zqlsat(jl,jk)
        zrcld = MIN(0.1_wp * zqlsat(jl,jk), 0.5_wp * (rcld(jl,jk) + rcld(jl,jk + 1)))
        IF (icpl_turb_clc == 1) THEN
          deltaq = MAX(dq1 * zdeltaq,(4._wp * dq2 + thicklay_fac) * zrcld)
        ELSE
          deltaq = dq1 * zdeltaq + (dq2 + dq3 * thicklay_fac) * zrcld
        END IF
        deltaq = MIN(deltaq,2._wp * zdeltaq)
        ! Enhance cloud cover in stratocumulus regions by assuming linear relationship between humidity and
        ! cloud cover (instead of quadratic). The exponent sc_exp varies linearly across critical EIS threshold, and
        ! for temperatures decreasing from -5C to -15C for a smoother transition between the default value of sc_exp=2
        ! and the stratocumulus-region value sc_exp=1.
        IF (stratocumulus(jl) .AND. pgeo(jl,jk) * grav_i <= zsc_top(jl) .AND. pgeo(jl,jk) * grav_i > tune_sc_invmin) THEN
          sc_exp = MAX(0._wp,MIN(exp_lim(jl),3._wp / tune_sc_eis * (peis(jl) - 0.75_wp * tune_sc_eis),0.1_wp &
              * (tt(jl,jk) + 15._wp - tmelt)))
        ELSE
          sc_exp = 0._wp
        END IF
        IF ((qv(jl,jk) + qc(jl,jk) - deltaq) > zqlsat(jl,jk)) THEN
          cc_turb_liq(jl,jk) = 1.0_wp
          qc_turb(jl,jk)   = qv(jl,jk) + qc(jl,jk) - zqlsat(jl,jk)
        ELSE
          ! asymmetry factor for water clouds and derived parameters;
          ! the asymmetry factor is reduced to 2 close to the surface because 'long tails' are unrealistic (and detrimental) in this
          ! case
          fac_sfc = MAX(0._wp,zqlsat(jl,jk) - (qv(jl,jk) + deltaq)) / deltaq &
              * MAX(0._wp,(tune_box_liq - zagl_lim(jl,jk)) / zagl_lim(jl,jk))
          fac_sfc = MIN(1._wp,fac_sfc)
          box_liq_asy = tune_box_liq_asy * (1._wp + 0.5_wp * thicklay_fac + rcld_asyfac * zrcld / zqlsat(jl,jk)) &
              * (1._wp - fac_sfc) + 2._wp * fac_sfc
          par1 = box_liq_asy + 1._wp
          par1=par1 * allow_overcast !setting allow_overcast<1 together with reduction of tune_box_liq_asy causes steeper CLC(RH) dependence
          !
          zaux = qv(jl,jk) + qc(jl,jk) + box_liq_asy * deltaq - zqlsat(jl,jk)
          !limit cloud cover to 1 is needed for allow_overcast<1
          cc_turb_liq(jl,jk) = MIN(1._wp,SIGN((ABS(zaux) / (par1 * deltaq))**(2._wp - sc_exp),zaux))
          ! compensating reduction of cloud water content if the thick-layer correction is active
          fac_aux = 1._wp &
              + fac_ccqc(jl) * (lvocv * zdqlsat_dT(jl,jk) + thicklay_fac) * MIN(1._wp,2.5_wp * (1._wp - cc_turb_liq(jl,jk)))
          IF (shallowcumulus(jl) .AND. cc_turb_liq(jl,jk) < 1.0_wp) THEN
            ! Modify shallow convective cloud cover over the ocean as function of cloud droplet number.
            ! Cloud cover values larger than tune_cu_mode are increased, values smaller than tune_cu_mode
            ! are decreased to represent mesoscale convective organization. This flattens the spurious
            ! maximum at clc~0.5 and results in a more U-shaped distribution with more clear-sky grid points
            ! and agrees better with satellite observations.
            ! - Compensating increase of cloud water content where shallow cumulus correction is active. Realistic?
            ! - The stronger shift for cc > cc_cu_mode helps to keep mean cloud cover constant.
            zaux = tune_cu_alfa * (tune_cu_cdnc - cloud_num(jl)) / tune_cu_cdnc
            zaux = MERGE(3.0_wp * zaux, zaux, cc_turb_liq(jl,jk) > cc_cu_mode)
            cc_turb_liq(jl,jk) = MAX(MIN(cc_turb_liq(jl,jk) + zaux * (cc_turb_liq(jl,jk) - cc_cu_mode),1.0_wp),0.0_wp)
          END IF
          IF (cc_turb_liq(jl,jk) > 0.0_wp) THEN
            qc_turb(jl,jk) = deltaq * cc_turb_liq(jl,jk)**2 / fac_aux
          ELSE
            qc_turb(jl,jk) = 0.0_wp
          END IF
        END IF

        IF (linit .OR. .NOT.lsgs_cond) THEN
          qc_sgs(jl,jk)      = REAL(MAX(0._wp, qc_turb(jl,jk) - qc(jl,jk)), vp)
          ttend_clcov(jl,jk) = 0._vp
        ELSE
          ttend_clcov(jl,jk) = REAL(lvocv / dtime * (MAX(0._wp, qc_turb(jl,jk) - qc(jl,jk)) - qc_sgs(jl,jk)), vp)
          qc_sgs(jl,jk)      = REAL(MAX(0._wp, qc_turb(jl,jk) - qc(jl,jk)), vp)
        END IF

        ! ice cloud
        rhcrit_sgsice = 1._wp - 0.25_wp * tune_sgsclifac * MAX(0._wp,0.75_wp - zqisat(jl,jk) / zqlsat(jl,jk))
        fac_aux = 1._wp - MIN(1._wp,MAX(0._wp,tt(jl,jk) - tm40) / 15._wp)

        IF (itype_icecloud_diag == 2) THEN
          ! the width of the PDF increases in upper troposphere due to gravity waves
          box_ice = tune_box_ice * MAX(MIN(SQRT(0.5_wp / rho(jl,jk)),2.0_wp),1.0_wp)
        ELSE
          box_ice = tune_box_ice
        END IF
        qi_mod = MERGE(MAX(qi(jl,jk), 0.1_wp * (qi(jl,jk) + qs(jl,jk))), qi(jl,jk), l_addsnow)
        qi_mod = qi_mod + fac_aux * MIN(1._wp,tune_sgsclifac * zrcld / (box_ice * zqisat(jl,jk))) * &
            MAX(0._wp,qv(jl,jk) - rhcrit_sgsice * zqisat(jl,jk))

        ! ice cloud: assumed box distribution, width 0.1 qisat, saturation above qv
        !            (qv is microphysical threshold for ice as seen by grid scale microphysics)
        IF (qi_mod > zcldlim) THEN
          deltaq  = box_ice * MIN(zqisat_m25, zqisat(jl,jk))     ! box width = 2*deltaq
          qisat_grid = MAX(qv(jl,jk), zqisat(jl,jk))             ! qsat grid-scale
          IF ((qv(jl,jk) + qi_mod - deltaq) > qisat_grid) THEN
            cc_turb_ice(jl,jk) = 1.0_wp
            qi_turb(jl,jk) = qi_mod
          ELSE
            zaux = MIN(40._wp * box_ice * (qi_mod + MAX(0._wp, qv(jl,jk) - zqisat(jl,jk))), &
                qv(jl,jk) + qi_mod + deltaq - qisat_grid)
            cc_turb_ice(jl,jk) = zaux / (2._wp * deltaq)
            IF (cc_turb_ice(jl,jk) > 0.0_wp) THEN
              qi_turb(jl,jk) = MAX(MIN(qi_mod,zqisat(jl,jk) * cc_turb_ice(jl,jk)), zaux**2 / (4._wp * deltaq))
            ELSE
              qi_turb(jl,jk) = 0.0_wp
            END IF
          END IF
        ELSE
          cc_turb_ice(jl,jk) = 0.0_wp
          qi_turb(jl,jk) = 0.0_wp
        END IF

        IF (itype_icecloud_diag == 2) THEN
          IF (qni(jl,jk) > zeps .AND. cc_turb_ice(jl,jk) > zeps .AND. qc(jl,jk) < zeps) THEN
            ! IWC threshold for radiatively relevant ice clouds based on cloud optical depth
            ! tau=Q_e*pi*r_e**2*N_i*dz and IWC=4/3*pi*rhoi*N_i*r_e**3 with Q_e=2.
            ! For tau=0.02-0.03 we retain most clouds that are relevant for LW and SW.
            ! Assuming spheres the prefactor would be sqrt(tau/0.028)**3 which is set to 1 m**-2 kg**2/3.
            zaux = SQRT(rho(jl,jk) * qni(jl,jk) * deltaz(jl,jk)**3)
            cc_turb_ice(jl,jk) = MIN(cc_turb_ice(jl,jk),rho(jl,jk) * qi_turb(jl,jk) * zaux)
            ! For ice clouds, the cloud fractions are modified and in the upper troposphere clc=0.5 is mapped to clc=1.
            ! The PDF scheme was originally formulated for turbulent boundary layer clouds, not for upper tropospheric cirrus.
            ! In a PDF-based scheme saturation corresponds to clc=0.5 whereas for spatially homogeneous clouds saturation is clc=1.
            ! This sub-grid variability assumption can differ for different cloud regimes. Here we assume that boundary layer
            ! clouds follow the original idea of the PDF scheme whereas upper tropospheric ice clouds are homogeneous. In between,
            ! we interpolate using pressure. In addition or instead, we could use TKE to identify the turbulent cloud regime
            ! but currently only rcld is provided which is the standard deviation for liquid clouds, not for ice clouds.
            zaux = 1.0_wp - 0.5_wp * MAX(MIN((850e2_wp - pp(jl,jk)) / (850e2_wp - 300e2_wp), 1.0_wp), 0.0_wp)
            cc_turb_ice(jl,jk) = MIN(EXP(LOG(cc_turb_ice(jl,jk) / zaux) / zaux), 1.0_wp)
          END IF
        ELSE
          ! reduce cloud cover fraction of very thin ice clouds, defined as clouds with a mixing ratio
          ! of less than 5% of the saturation mixing ratio w.r.t. ice at -50 deg C, roughly 2 mg/m3 at 200 hPa
          cc_turb_ice(jl,jk) = MIN(cc_turb_ice(jl,jk),qi_turb(jl,jk) / (0.05_wp * zqisat_m50))
        END IF


        cc_turb(jl,jk) = max(cc_turb_liq(jl,jk), cc_turb_ice(jl,jk))          ! max overlap liq/ice
        cc_turb(jl,jk) = min(max(0.0_wp,cc_turb(jl,jk)),1.0_wp)
        qc_turb(jl,jk) =     max(0.0_wp,qc_turb(jl,jk))
        qi_turb(jl,jk) =     max(0.0_wp,qi_turb(jl,jk))


        ! convective cloud
        ! reduction of decay time scale depending on saturation deficit
        p_tfac => tfac(jl,jk) ! Reduce array-indexing to speed up Code
        satdef_fac = 1._wp - MIN(0.9_wp, &
            & 125._wp * (p_tfac * (zqlsat(jl,jk) - qv(jl,jk)) + (1._wp - p_tfac) * (zqisat(jl,jk) - qv(jl,jk))))
        cc_conv(jl,jk) = (pmfude_rate(jl,jk) / rho(jl,jk)) &  ! cc = detrainment/rho / (Du/rho + 1/tau,decay)
            & / (pmfude_rate(jl,jk) / rho(jl,jk) + 1.0_wp / (taudecay(ktype(jl)) * satdef_fac))

        ! Option to add updraft core fraction to convective cloud fraction contribution
        IF (luse_core) THEN
          cc_conv(jl,jk) = cc_conv(jl,jk) + pcore(jl,jk)
        END IF

        ! optionally reduce clc toward a fixed value cc_cu_min for trade wind cumulus clouds over clean ocean
        cc_conv(jl,jk) = (1.0_wp - zaux_sc(jl)) * cc_conv(jl,jk) + zaux_sc(jl) * cc_cu_min

        ! detrainment water is defined as detrainment rate * updraft liquid water in layer below

        qc_conv(jl,jk) = cc_conv(jl,jk) * plu(jl,jkp1) * p_tfac ! ql up
        qi_conv(jl,jk) = cc_conv(jl,jk) * plu(jl,jkp1) * (1._wp - p_tfac)! qi up

        ! alternative formulation of source term for liquid convective clouds depending on detrained cloud water and RH;
        ! as most important difference, it uses the same clcov-qc relationship as turbulent clouds but is restricted to low mixing
        ! ratios
        qcc = MAX(0._wp, MIN(0.075_wp * tune_box_liq * zqlsat(jl,jk), (rhoc_tend(jl,jk) / rho(jl,jk)) * taudecay(ktype(jl)) * &
            (1._wp - 4._wp * (1._wp - qv(jl,jk) / zqlsat(jl,jk)))))
        cc_conv(jl,jk) = MAX(cc_conv(jl,jk),SQRT(qcc / (tune_box_liq * zqlsat(jl,jk))))
        qc_conv(jl,jk) = MAX(qcc,qc_conv(jl,jk))
        !
        cc_conv(jl,jk) = min(max(0.0_wp,cc_conv(jl,jk)),1.0_wp)
        qc_conv(jl,jk) = min(max(0.0_wp,qc_conv(jl,jk)),0.1_wp * qv(jl,jk))       ! qc limit to 10%qv
        qi_conv(jl,jk) = min(max(0.0_wp,qi_conv(jl,jk)),0.1_wp * qv(jl,jk))       ! qi limit to 10%qv

        IF (loutput_qnx) qx_conv(jl,jk) = qi_conv(jl,jk) + qc_conv(jl,jk)

      END DO
    END DO

    !$ACC LOOP SEQ
    DO jk = kstart,klev
      !$ACC LOOP GANG(STATIC: 1) VECTOR
      DO jl = kidia,kfdia
        cc_tot(jl,jk)  = max(cc_turb(jl,jk), cc_conv(jl,jk))
        qc_tot(jl,jk)  = max(qc_turb(jl,jk), qc_conv(jl,jk))
        qi_tot(jl,jk)  = max(qi_turb(jl,jk), qi_conv(jl,jk))
      END DO
    END DO

    ! Set stratocumulus output
    IF (loutput_strato) THEN
      !$ACC LOOP GANG(STATIC: 1) VECTOR
      DO jl = kidia,kfdia
        lstratocumulus(jl) = stratocumulus(jl)
      END DO
    END IF

    !$ACC END PARALLEL
    !$ACC WAIT(1)
    !$ACC END DATA
  END SUBROUTINE cldcov_koe

END MODULE mo_cldcov_koe
