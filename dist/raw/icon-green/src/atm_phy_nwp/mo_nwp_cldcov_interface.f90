! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!
!----------------------------------------------------------------
! This Module is the interface for ICON's cloud cover schemes. It
! has two tasks. First, it calls one of the different schemes
! controlled by:
!   atm_phy_nwp_config(jg)%inwp_cldcover =
!     0 - no clouds
!     1 - cloud cover koe
!     3  -clouds as in COSMO
!     4 - clouds as in turbulence
!     5 - grid-scale cloud cover [1 or 0]
! Second, it shares variables and/or function calls between the
! schemes to avoid duplication, that is:
!   - ensure total water vapor conservation (sanity check)
!   - the dusty cirrus description (ICON-ART)
!   - an in-cloud representation based on the fractional
!     standard deviation (FSD) of in-cloud water
!   - calculation of the inversion height for cloud cover koe
!
! The Koehler cloud cover scheme (cldcov_koe) is separated from
! ICON as a granule. Detailed information at:
! https://docs.icon-model.org/contribute/guidelines/contribution_guidelines.html
!     -> ICON Granules - Structure and Components
!
! Structure of the Granule:
! --------> mo_nwp_cldcov_interface <------- This Module
!           mo_nwp_cldcov_koe_driver
!           mo_cldcov_koe_public
!           mo_cldcov_koe
!           mo_cldcov_koe_types
!----------------------------------------------------------------

#include "omp_definitions.inc"
#include "consistent_fma.inc"

MODULE mo_nwp_cldcov_interface

  ! Basic ICON Infrastructure
  USE mo_kind,                    ONLY: wp,i4
  USE mo_model_domain,            ONLY: t_patch
  USE mo_parallel_config,         ONLY: nproma
  USE mo_impl_constants,          ONLY: min_rlcell_int
  USE mo_impl_constants_grf,      ONLY: grf_bdywidth_c
  USE mo_loopindices,             ONLY: get_indices_c
  USE mo_exception,               ONLY: finish
  USE mo_fortran_tools,           ONLY: init, init_contiguous_l, set_acc_host_or_device

  ! ICON Configuration
  USE mo_radiation_config,        ONLY: fsd_background, lcalculate_fsd, fsd_gridlen
  USE mo_nwp_tuning_config,       ONLY: tune_sc_eis
  USE mo_atm_phy_nwp_config,      ONLY: atm_phy_nwp_config, zcldlim
  USE mo_turbdiff_config,         ONLY: turbdiff_config
  USE mo_run_config,              ONLY: iqv, iqc, iqi, iqni, lart
  USE mo_ensemble_pert_config,    ONLY: use_ensemble_pert
  USE mo_nonhydrostatic_config,   ONLY: kstart_moist

  ! ICON data management
  USE mo_nonhydro_types,          ONLY: t_nh_prog, t_nh_diag, t_nh_metrics
  USE mo_nwp_phy_types,           ONLY: t_nwp_phy_diag
  USE mo_nwp_lnd_types,           ONLY: t_lnd_prog
  USE mo_ext_data_types,          ONLY: t_external_data
  USE mo_nwp_phy_types,           ONLY: t_nwp_phy_tend

  ! ICON Physics Packages - Cloud Cover
  USE mo_cloud_cover,             ONLY: cloud_cover_config, cloud_cover_simple
  USE mo_nwp_cldcov_koe_driver,   ONLY: nwp_cldcov_koe_driver_init, nwp_cldcov_koe_driver
  USE mo_cover_cosmo,             ONLY: cover_cosmo
  USE mo_cloud_diag,              ONLY: cloud_diag

  ! ICON Physics Packages - Other
  USE mo_cufunctions,             ONLY: foealfcu ! liquid fraction as in Tiedtke/Bechtold convection
  USE mo_fsd,                     ONLY: calculate_fsd_mod
  USE mo_util_phys,               ONLY: inversion_height_index

  ! ART
#ifdef __ICON_ART
  USE mo_art_config,              ONLY: art_config
  USE mo_art_data,                ONLY: p_art_data
  USE mo_art_atmo_data,           ONLY: t_art_atmo
  USE mo_art_cover_koe,           ONLY: art_cover_dusty
#endif

  IMPLICIT NONE

  PRIVATE

  PUBLIC :: nwp_cldcov_init
  PUBLIC :: nwp_cldcov

  CHARACTER(len=*), PARAMETER :: modname = 'mo_nwp_cldcov_interface'

CONTAINS

  SUBROUTINE nwp_cldcov_init(jg)
    INTEGER, INTENT(IN) :: jg
    ! Local variables
#ifdef _OPENACC
    CHARACTER(len=*), PARAMETER :: routine = modname//':nwp_cldcov_init'
#endif

#ifdef _OPENACC
    SELECT CASE (atm_phy_nwp_config(jg)%inwp_cldcover)
    CASE (3)
      CALL finish(routine, "inwp_cldcover=3 is not possible with OpenACC.")
    CASE (4)
      CALL finish(routine, "inwp_cldcover=4 is not possible with OpenACC.")
    END SELECT
#endif

    SELECT CASE (atm_phy_nwp_config(jg)%inwp_cldcover)
    CASE (1) ! cldcov_koe
      CALL nwp_cldcov_koe_driver_init(jg, first_init=.TRUE.)
    CASE DEFAULT ! All other schemes
      cloud_cover_config(jg)%icldscheme = atm_phy_nwp_config(jg)%inwp_cldcover
      cloud_cover_config(jg)%clc_diag   = turbdiff_config(jg)%clc_diag
      cloud_cover_config(jg)%q_crit     = turbdiff_config(jg)%q_crit

      ! This updates all components of cloud_cover_config as they are statically allocated
      !$ACC ENTER DATA CREATE(cloud_cover_config(jg:jg))
      !$ACC UPDATE DEVICE(cloud_cover_config(jg:jg)) ASYNC(1)
    END SELECT

  END SUBROUTINE nwp_cldcov_init


  SUBROUTINE nwp_cldcov(patch, diag, prog, prog_rcf, prm_diag,  &
      &                 lnd_prog_new, metrics,                  &
      &                 ext_data, lredgrid, lacc, linit, dtime, &
      &                 prm_nwp_tend)

    TYPE(t_patch), INTENT(IN) :: patch                        !< domain information
    TYPE(t_nh_diag), TARGET, INTENT(INOUT) :: diag            !< diagnostic variables
    TYPE(t_nh_prog), TARGET, INTENT(INOUT) :: prog            !< prognostic variables
    TYPE(t_nh_prog), TARGET, INTENT(INOUT) :: prog_rcf        !< prognostic variables reduced calling frequency
    TYPE(t_nwp_phy_diag), INTENT(INOUT) :: prm_diag           !< physics diagnostics
    TYPE(t_lnd_prog), INTENT(INOUT) :: lnd_prog_new           !< land prognostic variables
    TYPE(t_nh_metrics), INTENT(IN) :: metrics                 !< metric variables
    TYPE(t_external_data), INTENT(INOUT) :: ext_data          !< external data
    LOGICAL, INTENT(IN) :: lredgrid                           !< use reduced grid for radiation
    LOGICAL, INTENT(IN) :: lacc                               !< parameter to prevent openacc during init
    LOGICAL, INTENT(IN) :: linit                              !< .TRUE. if initialization call (to separate from lazy init in EPS mode)
    REAL(wp), INTENT(IN) :: dtime                             !< fast physics time step (s)
    TYPE(t_nwp_phy_tend),TARGET,INTENT(INOUT) :: prm_nwp_tend !< Physics tendencies

    ! Local variables
    CHARACTER(len=*), PARAMETER :: routine = modname//':nwp_cldcov'
    INTEGER :: jc, jk, jb, jg                              !< loop indices
    INTEGER :: rl_start, rl_end                            !< start/end indiced of chosen area (progn.; incl. boundary zone; ...)
    INTEGER :: i_startblk, i_endblk                        !< blocks
    INTEGER :: i_startidx, i_endidx                        !< slices
    INTEGER :: kc_entr_zone(nproma)                        !< inversion height diagnostic for cloud cover with stratocumulus
    REAL(wp), CONTIGUOUS, POINTER :: pt_qni(:,:) => NULL() !< pointers to pass qni to cloud_cover
    REAL(wp) :: tfac(nproma,patch%nlev)                    !< factor controlling partitioning between cloud water and cloud ice
    LOGICAL :: lstratocumulus(nproma)                      !< stratocumulus flag
    REAL(wp) :: qx_conv(nproma, patch%nlev)                !< Convective condensate (kg kg-1)
    LOGICAL :: lcalculate_ice_fsd                          !< FSD for the ice phase
    LOGICAL :: lzacc
    CHARACTER(len=256) :: finish_string                    !< Error Message printed from finish-rotine


#ifdef __ICON_ART
    TYPE(t_art_atmo), POINTER :: art_atmo => NULL()
#endif

    ! Local variables for cover_cosmo
    LOGICAL :: lprog_qi
    INTEGER(i4) :: itype_wcld, icldm_rad
    REAL(wp), DIMENSION(nproma, patch%nlev) :: cc_turb, cc_conv, p0


    !$ACC DATA &
    !$ACC   CREATE(kc_entr_zone, tfac, qx_conv, lstratocumulus, lcalculate_ice_fsd) &
    !$ACC   CREATE(cc_turb, cc_conv, p0) &  !! For cover_cosmo, cloud_diag
    !$ACC   IF(lacc)
    CALL init(qx_conv, lacc=lacc)
    CALL init_contiguous_l(lstratocumulus,nproma,.FALSE.,lacc=lacc)

    jg = patch%id

    ! Reset constants in case of parameter perturbations
    IF (use_ensemble_pert) THEN
      IF (atm_phy_nwp_config(jg)%inwp_cldcover == 1) THEN
        ! This is a short init optimized for the EPS perturbation scheme which modifies
        ! a set of parameters, currently: tune_box_liq, tune_box_liq_asy, tune_thicklayfac
        ! For experiments with EPS-perutbations with a different set please use first_init=.true.
        ! or change the driver and granule routines.
        CALL nwp_cldcov_koe_driver_init(jg,first_init=.FALSE.)
      END IF
    END IF

    ! When using a reduced grid for radiation, part of the boundary points need
    ! to be included in order to compute spatial gradients for back-interpolation
    IF (lredgrid) THEN
      rl_start = grf_bdywidth_c - 1
    ELSE
      rl_start = grf_bdywidth_c + 1
    END IF
    rl_end     = min_rlcell_int
    i_startblk = patch%cells%start_block(rl_start)
    i_endblk   = patch%cells%end_block(rl_end)

    ! FSD for the ice phase can only be calculated if deep convection parameterization is active
    ! Create separate logical for ice FSD, and set to .false. if deep convection param is inactive.
    lcalculate_ice_fsd = lcalculate_fsd
    IF (lcalculate_fsd .AND. (atm_phy_nwp_config(jg)%lshallowconv_only &
        & .OR. atm_phy_nwp_config(jg)%lgrayzone_deepconv &
        & .OR. atm_phy_nwp_config(jg)%inwp_convection == 0)) THEN
      lcalculate_ice_fsd=.FALSE.
      ! No warning since there is the identical check with a warning in the nml_crosscheck
    END IF


#ifndef __GFORTRAN__
    ! FIXME: libgomp seems to run in deadlock here
    !$OMP PARALLEL DO PRIVATE(jb,i_startidx,i_endidx,kc_entr_zone,tfac,lstratocumulus,qx_conv) &
    !$OMP ICON_OMP_GUIDED_SCHEDULE
#endif
    DO jb = i_startblk, i_endblk
      !-----------------------------------------------------------------------
      CALL get_indices_c(patch, jb, i_startblk, i_endblk, &
          &                i_startidx, i_endidx, rl_start, rl_end)

      ! Set cloud fields for stratospheric levels to zero
      CALL set_acc_host_or_device(lzacc, lacc)
      !$ACC PARALLEL IF(lzacc) DEFAULT(PRESENT) ASYNC(1)
      !$ACC LOOP SEQ
      DO jk = 1, kstart_moist(jg) - 1
        !$ACC LOOP GANG(STATIC: 1) VECTOR
        DO jc = i_startidx, i_endidx
          prm_diag%tot_cld(jc,jk,jb,iqv) = prog_rcf%tracer(jc,jk,jb,iqv)
          prm_diag%tot_cld(jc,jk,jb,iqc) = 0.0_wp
          prm_diag%tot_cld(jc,jk,jb,iqi) = 0.0_wp
          prm_diag%clc(jc,jk,jb)         = 0.0_wp
        END DO
      END DO
      !$ACC END PARALLEL

      !-----------------------------------------------------------------------
      SELECT CASE (atm_phy_nwp_config(jg)%inwp_cldcover) ! Select desired cloud cover framework

        !-----------------------------------------------------------------------
      CASE (0, 5)
        !$ACC WAIT(1)
        CALL cloud_cover_simple(                       &
            &  inwp_cldcover=atm_phy_nwp_config(jg)%inwp_cldcover, & !! in: Select case
            &  kidia=i_startidx,                       & !! in: horizonal begin index
            &  kfdia=i_endidx,                         & !! in: horizonal end index
            &  kstart=kstart_moist(jg),                & !! in: vert. vector length
            &  klev=patch%nlev,                        & !! in: vert. vector length
            &  zcldlim=zcldlim,                        & !! in: threshold of cloud water/ice
            &  qv=prog_rcf%tracer(:,:,jb,iqv),         & !! in: spec. humidity
            &  qc=prog_rcf%tracer(:,:,jb,iqc),         & !! in: cloud water
            &  qi=prog_rcf%tracer(:,:,jb,iqi),         & !! in: cloud ice mass
            &  lacc=lacc,                              & !! in
            &  cc_tot=prm_diag%clc(:,:,jb),            & !! out: cloud cover
            &  qv_tot=prm_diag%tot_cld(:,:,jb,iqv),    & !! out: qv       -"-
            &  qc_tot=prm_diag%tot_cld(:,:,jb,iqc),    & !! out: clw      -"-
            &  qi_tot=prm_diag%tot_cld(:,:,jb,iqi)     & !! out: ci       -"-
            &  )

        !-----------------------------------------------------------------------
      CASE (1) ! Cloud Cover KOE
        !$ACC PARALLEL IF(lacc) DEFAULT(PRESENT) ASYNC(1)
        !$ACC LOOP SEQ
        DO jk = kstart_moist(jg),patch%nlev
          !$ACC LOOP GANG VECTOR
          DO jc = i_startidx,i_endidx
            ! Precalculate tfac = foealfa = liquid/(liquid+ice), partitioning between cloud water and cloud ice
            tfac(jc,jk) = foealfcu(diag%temp(jc,jk,jb))
          END DO
        END DO
        !$ACC END PARALLEL

        ! Inversion height is calculated only if tune_sc_eis is set to a non-default value
        IF (tune_sc_eis < 1000._wp) THEN
          ! inversion height diagnostic for EIS-based stratocumulus parameterization in cldcov_koe_scheme_run
          ! ( for efficiency reasons this could be integrated in cldcov_koe (mo_cldcov_koe) and called with an index list )
          CALL inversion_height_index(               &
              &  metrics%z_mc(:,:,jb),               &
              &  metrics%z_ifc(:,patch%nlev + 1,jb), &
              &  prog_rcf%tracer(:,:,jb,iqc),        &
              &  diag%temp(:,:,jb),                  &
              &  prog%exner(:,:,jb),                 &
              &  i_startidx,                         &
              &  i_endidx,                           &
              &  kstart_moist(jg),                   &
              &  patch%nlev,                         &
              &  patch%nlev,                         &
              &  prm_diag%k_inversion(:,jb),         &
              &  kc_entr_zone(:),                    &
              &  lacc=lacc)

        ELSE ! do not calculate inversion height
          !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1) IF(lacc)
          !$ACC LOOP GANG VECTOR
          DO jc = i_startidx, i_endidx
            prm_diag%k_inversion(jc,jb) = patch%nlev
            kc_entr_zone(jc)            = patch%nlev
          END DO
          !$ACC END PARALLEL
        END IF ! calculate inversion height

        IF (iqni > 0) THEN
          pt_qni => prog_rcf%tracer(:,:,jb,iqni)
        ELSEIF (iqi > 0) THEN
          pt_qni => prog_rcf%tracer(:,:,jb,iqi)  ! avoid NOT PRESENT issue on GPU
        END IF

        !$ACC WAIT(1)
        CALL nwp_cldcov_koe_driver( &
            & patch,                &
            & diag,                 &
            & prog,                 &
            & prog_rcf,             &
            & prm_diag,             &
            & metrics,              &
            & lacc,                 &
            & i_startidx,           &
            & i_endidx,             &
            & linit,                &
            & dtime,                &
            & prm_nwp_tend,         &
            & pt_qni,               &
            & tfac,                 &
            & lstratocumulus,       &
            & qx_conv,              &
            & jb                    &
            & )

        ! Not possible with OpenACC. In case inwp_cldcover=3/4 with OpenACC the error message is dropped in nwp_cldcov_init
#ifndef _OPENACC
        !-----------------------------------------------------------------------
        CASE(3) ! clouds as in COSMO
        !$ACC WAIT(1)
        !$ACC PARALLEL IF(lzacc) DEFAULT(PRESENT) ASYNC(1)

        lprog_qi   = .TRUE.       ! .true.: running with cloud ice
        icldm_rad  = 3            ! 3:      standard COSMO/GME
        itype_wcld = 2            ! cloud calculation in cloud_diag (only active if used)
        p0         = 0.0_wp       ! base state presssure set to zero, pp is full pressure
        !DO jc = kidia,kfdia
        !  t_g(jc)  = tt(jc,klev)  ! should be surface temperature!
        !ENDDO

        CALL cover_cosmo(                       &
            &  nproma,                          & ! number of grid points in zonal direction
            &  patch%nlev,                      & ! number of grid points in vertical direction
            &  i_startidx,                      & ! start- and end-indices for computing the radiation (i-start)
            &  i_endidx,                        & !    -"- (i-end)
            &  kstart_moist(jg),                & ! vertical start index
            &  diag%temp(:,:,jb),               & ! temperature                               (  K  )
            &  diag%pres_sfc(:,jb),             & ! surface pressure                          ( Pa  )
            &  p0,                              & ! reference pressure at full levels         ( Pa  )
            &  diag%pres(:,:,jb),               & ! deviation from the reference pressure     ( Pa  )
            &  metrics%geopot_agl(:,:,jb),      & ! geopotential                              (m2/s2)
            &  prog_rcf%tracer(:,:,jb,iqv),     & ! specific water vapor content              (kg/kg)
            &  prog_rcf%tracer(:,:,jb,iqc),     & ! specific cloud water content              (kg/kg)
            &  prog_rcf%tracer(:,:,jb,iqi),     & ! specific cloud ice content                (kg/kg)
            &  prm_diag%rcld(:,:,jb),           & ! standard deviation of saturation deficit
            &  lnd_prog_new%t_g(:,jb),          & ! weighted surface temperature              (  K  )
            &  cc_turb,                         & ! OUT: subgrid-scale stratiform cloud cover (  1  )
            &  cc_conv,                         & ! OUT: cloud cover due to convection        (  1  )
            &  cloud_cover_config(jg)%clc_diag, & ! IN: cloud cover at saturation in statistical cloud diagnostic
            &  cloud_cover_config(jg)%q_crit,   & ! IN: critical value for normalized super-saturation
            &  icldm_rad,                       & ! mode of cloud representation in radiation parametr.
            &  itype_wcld,                      & ! type of water cloud diagnosis
            &  lprog_qi,                        & ! if .TRUE., running with cloud ice
            &  ext_data%atm%llsm_atm_c(:,jb),   & ! landpoint mask
            &  prm_diag%locum(:,jb),            & ! in:  convection on/off
            &  prm_diag%mbas_con(:,jb),         & ! in:  convective cloud base
            &  prm_diag%mtop_con(:,jb),         & ! in:  convective cloud top
            &  prm_diag%tot_cld(:,:,jb,iqv),    & ! OUT: water vapour mixing ratio
            &  prm_diag%clc(:,:,jb),            & ! OUT: cloud cover in each layer
            &  prm_diag%tot_cld(:,:,jb,iqc),    & ! OUT: liquid water mixing ratio
            &  prm_diag%tot_cld(:,:,jb,iqi)     & ! OUT: ice mixing ratio
            & )

        !cc_tot = cc_turb   ! CC=turb for testing
        !cc_tot = cc_conv   ! CC=conv for testing

        !$ACC END PARALLEL
        !$ACC WAIT(1)

        !-----------------------------------------------------------------------
        CASE(4) ! cloud cover as in turbulence
        !$ACC WAIT(1)
        !$ACC PARALLEL IF(lzacc) DEFAULT(PRESENT) ASYNC(1)

        itype_wcld = 2     ! 2: Gaussian calculation; 1: Sundqvist type
        p0         = 0.0_wp! base state presssure set to zero, pp is full pressure

        CALL cloud_diag(                        &
            &  prm_diag%clc(:,:,jb),            & !! out: cloud cover
            &  prm_diag%tot_cld(:,:,jb,iqc),    & !! out: clw      -"-
            &  i_startidx,                      & !! in: horizonal begin index
            &  i_endidx,                        & !! in: horizonal end index
            &  1,                               &
            &  1,                               &
            &  kstart_moist(jg),                & !! in: vert. vector length
            &  patch%nlev,                      & !! in: vert. vector length
            &  nproma,                          & !! in: horiz. vector length
            &  1,                               &
            &  patch%nlev,                      & !! in: vert. vector length
            &  diag%temp(:,:,jb),               & !! in: temperature at full levels
            &  prog_rcf%tracer(:,:,jb,iqv),     & !! in: spec. humidity
            &  prog_rcf%tracer(:,:,jb,iqc),     & !! in: cloud water
            &  diag%pres(:,:,jb),               & !! in: pressure at full levels
            &  p0,                              &
            &  prm_diag%rcld(:,:,jb),           & !! in:  standard deviation of saturation deficit
            &  diag%pres_sfc(:,jb),             & !! in: surface pressure at full levels
            &  cloud_cover_config(jg)%clc_diag, & !! in: configuration
            &  cloud_cover_config(jg)%q_crit,   & !! in: configuration
            &  itype_wcld                       &
            &  )

        prm_diag%tot_cld(:,:,jb,iqi) = 0.0_wp
        !$ACC END PARALLEL
        !$ACC WAIT(1)

#endif
        !-----------------------------------------------------------------------
      CASE DEFAULT ! Wrong inwp_cldcover
        WRITE(finish_string, '(A,I0,A)') 'inwp_cldcover=', &
            atm_phy_nwp_config(jg)%inwp_cldcover, ' is not implemented yet.'
        CALL finish(routine, trim(finish_string))

        !-----------------------------------------------------------------------
      END SELECT !inwp_cldcover

      CALL nwp_cldcov_sanity_check(               &
          &  kidia=i_startidx,                    & !! in: horizonal begin index
          &  kfdia=i_endidx,                      & !! in: horizonal end index
          &  kstart=kstart_moist(jg),             & !! in: vert. vector length
          &  klev=patch%nlev,                     & !! in: vert. vector length
          &  qv=prog_rcf%tracer(:,:,jb,iqv),      & !! in: spec. humidity
          &  qc=prog_rcf%tracer(:,:,jb,iqc),      & !! in: cloud water
          &  qi=prog_rcf%tracer(:,:,jb,iqi),      & !! in: cloud ice mass
          &  cc_tot=prm_diag%clc(:,:,jb),         & !! out: cloud cover
          &  qv_tot=prm_diag%tot_cld(:,:,jb,iqv), & !! out: qv       -"-
          &  qc_tot=prm_diag%tot_cld(:,:,jb,iqc), & !! out: clw      -"-
          &  qi_tot=prm_diag%tot_cld(:,:,jb,iqi), & !! out: ci       -"-
          &  lacc=lacc                            &
          )

#ifdef __ICON_ART
      ! dusty cirrus parameterization for ICON-ART prognostic 3D mineral dust
      IF (lart .AND. art_config(jg)%lart_dusty_cirrus) THEN
        art_atmo => p_art_data(jg)%atmo
        CALL art_cover_dusty(                                          &
            &  kidia=i_startidx,                                       & !! in: horizonal begin index
            &  kfdia=i_endidx,                                         & !! in: horizonal end index
            &  klon=nproma,                                            & !! in: horiz. vector length
            &  kstart=kstart_moist(jg),                                & !! in: vert. vector length
            &  klev=patch%nlev,                                        &
            &  deltaz=metrics%ddqz_z_full(:,:,jb),                     & !! in:  layer thickness
            &  tt=diag%temp(:,:,jb),                                   & !! in:  temperature at full levels
            &  rho=prog%rho(:,:,jb),                                   & !! in:  density
            &  qv=prog_rcf%tracer(:,:,jb,iqv),                         & !! in:  water vapor
            &  dusta=prog_rcf%tracer(:,:,jb,art_atmo%idust_insol_acc), & !! in:  dust_insol_acc (resp. dusta)
            &  dustb=prog_rcf%tracer(:,:,jb,art_atmo%idust_insol_coa), & !! in:  dust_insol_coa (resp. dustb)
            &  dustc=prog_rcf%tracer(:,:,jb,art_atmo%idust_giant),     & !! in:  dust_giant     (resp. dustc)
            &  dustyci_crit=art_config(jg)%rart_dustyci_crit,          & !! in:  dust threshold for dusty cirrus
            &  dustyci_rhi=art_config(jg)%rart_dustyci_rhi,            & !! in:  rhi  threshold for dusty cirrus
            &  lacc=lacc,                                              & !! in
            &  cc_tot=prm_diag%clc(:,:,jb),                            & !! out: cloud fraction
            &  qi_tot=prm_diag%tot_cld(:,:,jb,iqi)                     & !! out: qi
            &  )
        NULLIFY(art_atmo)
      END IF ! lart, lart_dusty_cirrus
#endif

      ! FSD calculation
      IF (lcalculate_fsd) THEN
        CALL calculate_fsd_mod(                       &
            &  kidia=i_startidx,                      & !! in: horizonal begin index
            &  kfdia=i_endidx,                        & !! in: horizonal end index
            &  klon=nproma,                           & !! in: horiz. vector length
            &  kstart=kstart_moist(jg),               & !! in: vert. vector length
            &  klev=patch%nlev,                       & !! in: vert. vector length
            &  lacc=lacc,                             & !! in
            &  lcalculate_ice_fsd=lcalculate_ice_fsd, & !! in:    whether ice FSD is to be calculated
            &  deltaz=metrics%ddqz_z_full(:,:,jb),    & !! in:    layer thickness
            &  qv=prog_rcf%tracer(:,:,jb,iqv),        & !! in: spec. humidity
            &  qi=prog_rcf%tracer(:,:,jb,iqi),        & !! in: cloud ice mass
            &  fsd_background=fsd_background,         & !! in:    default FSD value
            &  fsd_gridlen=fsd_gridlen(jg),           & !! in:    assumed horizontal grid spacing in km
            &  cc_tot=prm_diag%clc(:,:,jb),           & !! in: cloud cover
            &  qv_tot=prm_diag%tot_cld(:,:,jb,iqv),   & !! in: qv       -"-
            &  qc_tot=prm_diag%tot_cld(:,:,jb,iqc),   & !! in: clw      -"-
            &  qi_tot=prm_diag%tot_cld(:,:,jb,iqi),   & !! in: ci       -"-
            &  qx_conv=qx_conv(:,:),                  & !! in: convective condensate
            &  stratocumulus=lstratocumulus(:),       & !! in: stratocumulus flag
            &  zcldlim=zcldlim,                       & !! in: threshold of cloud water/ice
            &  fsd=prm_diag%cloud_fsd(:,:,jb)         & !! out: fractional standard deviation
            &  )
      END IF

    END DO !jb
#ifndef __GFORTRAN__
    !$OMP END PARALLEL DO
#endif

    !$ACC END DATA

  END SUBROUTINE nwp_cldcov


  SUBROUTINE nwp_cldcov_sanity_check(   &
      & kidia, kfdia, kstart, klev,     & !< in:    dimensions (turn off physics above kstart)
      & qv, qc, qi,                     & !< in: prognostic cloud variables
      & cc_tot, qv_tot, qc_tot, qi_tot, & !< out:   cloud output diagnostic
      & lacc)

    INTEGER(KIND=i4), INTENT(IN) ::  &
        & kidia,  &                      !< horizontal start index
        & kfdia,  &                      !< horizontal end   index
        & kstart, &                      !< vertical start index (turn off physics above)
        & klev                           !< vertical dimension

    REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) ::  &
        & qv, &                          !< specific water vapor content (kg/kg)
        & qc, &                          !< specific cloud water content (kg/kg)
        & qi                             !< specific cloud ice   content (kg/kg)

    LOGICAL, OPTIONAL, INTENT(IN) :: lacc
    LOGICAL :: lzacc

    REAL(KIND=wp), DIMENSION(:,:), INTENT(INOUT) ::   &
        & cc_tot, &                      !< cloud cover diagnostic
        & qv_tot, &                      !< specific water vapor content diagnostic       (kg/kg)
        & qc_tot, &                      !< specific cloud water content diagnostic       (kg/kg)
        & qi_tot                         !< specific cloud ice   content diagnostic       (kg/kg)

    INTEGER(KIND=i4) :: jl, jk
    REAL(KIND=wp) :: zf_ice

    CALL set_acc_host_or_device(lzacc, lacc)

    ! total water vapor by conservation of grid-scale total water
    !PREVENT_INCONSISTENT_IFORT_FMA
    !$ACC PARALLEL IF(lzacc) DEFAULT(PRESENT) ASYNC(1)
    !$ACC LOOP SEQ
    DO jk = kstart,klev
      !$ACC LOOP GANG(STATIC: 1) VECTOR PRIVATE(zf_ice)
      DO jl = kidia,kfdia
        qv_tot(jl,jk) = qv(jl,jk) + qc(jl,jk) + qi(jl,jk) - qc_tot(jl,jk) - qi_tot(jl,jk)

        ! sanity check 2: qv_tot > 0.1 qv (take qc, qi if available)
        IF (qv_tot(jl,jk) < 0.1_wp * qv(jl,jk)) THEN
          zf_ice = qi_tot(jl,jk) / MAX(zcldlim,qc_tot(jl,jk) + qi_tot(jl,jk))
          qc_tot(jl,jk) = MAX(0._wp, qc_tot(jl,jk) + (qv_tot(jl,jk) - 0.1_wp * qv(jl,jk)) * (1.0_wp - zf_ice))
          qi_tot(jl,jk) = MAX(0._wp, qi_tot(jl,jk) + (qv_tot(jl,jk) - 0.1_wp * qv(jl,jk)) * zf_ice)
          qv_tot(jl,jk) = 0.1_wp * qv(jl,jk)
        END IF

        ! sanity check 3: remove 'epsilon' clouds
        IF (qc_tot(jl,jk) + qi_tot(jl,jk) < zcldlim) THEN
          qv_tot(jl,jk) = qv_tot(jl,jk) + qc_tot(jl,jk) + qi_tot(jl,jk)
          qc_tot(jl,jk) = 0.0_wp
          qi_tot(jl,jk) = 0.0_wp
          cc_tot(jl,jk) = 0.0_wp
        END IF
      END DO
    END DO
    !$ACC END PARALLEL
    !$ACC WAIT(1)
  END SUBROUTINE nwp_cldcov_sanity_check

END MODULE mo_nwp_cldcov_interface
