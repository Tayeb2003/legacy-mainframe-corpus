! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!
! ---------------------------------------------------------------
! The Koehler cloud cover scheme (cldcov_koe) is separated from
! ICON as a granule. This module is the driver, to call the
! granule from ICON. Detailed information at:
! https://docs.icon-model.org/contribute/guidelines/contribution_guidelines.html
!     -> ICON Granules - Structure and Components
!
! Structure of the Granule:
!           mo_nwp_cldcov_interface
! --------> mo_nwp_cldcov_koe_driver <------- This Module
!           mo_cldcov_koe_public
!           mo_cldcov_koe
!           mo_cldcov_koe_types
!----------------------------------------------------------------

MODULE mo_nwp_cldcov_koe_driver

  ! Basic ICON Infrastructure
  USE mo_kind,                  ONLY: wp
  USE mo_exception,             ONLY: finish
  USE mo_parallel_config,       ONLY: nproma
  USE mo_model_domain,          ONLY: t_patch
  USE mo_impl_constants,        ONLY: max_dom
  USE mo_fortran_tools,         ONLY: set_acc_host_or_device

  ! ICON Configuration
  USE mo_nwp_tuning_config,     ONLY: tune_box_liq, tune_box_liq_asy, tune_thicklayfac, tune_sgsclifac, icpl_turb_clc, &
      allow_overcast, tune_sc_eis, tune_sc_invmin, tune_sc_invmax, tune_box_ice, &
      tune_cu_alfa, tune_cu_cdnc, tune_box_liq_sfc_fac, tune_tau_shallow, tune_tau_mid, tune_tau_deep
  USE mo_ensemble_pert_config,  ONLY: box_liq_sv, thicklayfac_sv, box_liq_asy_sv
  USE mo_radiation_config,      ONLY: lcalculate_fsd
  USE mo_atm_phy_nwp_config,    ONLY: atm_phy_nwp_config, itype_icecloud_diag, zcldlim
  USE mo_nonhydrostatic_config, ONLY: kstart_moist
  USE mo_run_config,            ONLY: iqv, iqc, iqi, iqs

  ! ICON data management
  USE mo_nonhydro_types,        ONLY: t_nh_prog, t_nh_diag, t_nh_metrics
  USE mo_nwp_phy_types,         ONLY: t_nwp_phy_diag, t_nwp_phy_tend

  ! Granule: cldcov_koe
  USE mo_granules_phys,         ONLY: init_satpres_coeffs
  USE mo_cldcov_koe_public,     ONLY: t_cldcov_koe_input, t_cldcov_koe_variables, cldcov_koe_public_init, cldcov_koe_public

  IMPLICIT NONE

  PRIVATE

  PUBLIC :: nwp_cldcov_koe_driver_init,  nwp_cldcov_koe_driver

  ! NOTE: Currently, all components of this type are statically allocated.
  !       If you want to introduce dynamically allocated components, please
  !       adjust the `$ACC UPDATE DEVICE(koe_intern(jg:jg))` in init below.
  TYPE(t_cldcov_koe_input), DIMENSION(max_dom) :: koe_intern


CONTAINS

  !!
  !! Initialization routine
  !! called once for each domain in mo_nwp_phy_init
  !!
  SUBROUTINE nwp_cldcov_koe_driver_init(jg, first_init)

    INTEGER, INTENT(IN) :: jg         !< Domain index
    LOGICAL, INTENT(IN) :: first_init !< If .false., only update values changed for EPS

    ! Local variables
    INTEGER :: error_code               !< Return code

    TYPE(t_cldcov_koe_input) :: koe_input

    IF (first_init) THEN ! Main Init scheme
      ! initialize lookup table constants for saturation vapour pressure calculations
      error_code = init_satpres_coeffs(atm_phy_nwp_config(1)%itype_satpres_coeffs)
      IF (error_code /= 0) THEN
        ! Currently there is only one possible error code
        CALL finish('mo_nwp_cldcov_koe_driver:nwp_cldcov_koe_driver_init', &
            'itype=2 for init_satpres_coeffs is not supported on Cray OpenACC (Lumi)')
      END IF

      ! use a switch and a config-param if there are more than one cloud cover scheme
      ! Fill constants of cldcov_koe granule input struct

      koe_input%tune_box_liq     = tune_box_liq
      koe_input%tune_box_liq_asy = tune_box_liq_asy
      koe_input%tune_thicklayfac = tune_thicklayfac
      koe_input%tune_sgsclifac   = tune_sgsclifac
      koe_input%icpl_turb_clc    = icpl_turb_clc
      koe_input%allow_overcast   = allow_overcast
      koe_input%tune_sc_eis      = tune_sc_eis
      koe_input%tune_sc_invmin   = tune_sc_invmin
      koe_input%tune_sc_invmax   = tune_sc_invmax
      koe_input%tune_box_ice     = tune_box_ice
      koe_input%tune_cu_alfa     = tune_cu_alfa
      koe_input%tune_cu_cdnc     = tune_cu_cdnc
      koe_input%box_liq_sv       = box_liq_sv
      koe_input%thicklayfac_sv   = thicklayfac_sv
      koe_input%box_liq_asy_sv   = box_liq_asy_sv
      koe_input%tune_tau_shallow = tune_tau_shallow
      koe_input%tune_tau_mid     = tune_tau_mid
      koe_input%tune_tau_deep    = tune_tau_deep
      koe_input%itype_icecloud_diag = itype_icecloud_diag
      koe_input%zcldlim          = zcldlim

      ! Snow is added to qi_dia in three cases:
      ! 1) No coupling of reff with radiation
      ! 2) No param for reff
      ! 3) Using the original RRTM parameterization for reff
      koe_input%l_addsnow = (atm_phy_nwp_config(jg)%icpl_rad_reff == 0) .OR. &
          & (atm_phy_nwp_config(jg)%icalc_reff == 0) .OR. (atm_phy_nwp_config(jg)%icalc_reff == 101)

      koe_input%lsgs_cond            = atm_phy_nwp_config(jg)%lsgs_cond ! subgrid-scale condensation
      koe_input%loutput_strato       = lcalculate_fsd                   ! Stratocumulus output needed by FSD
      koe_input%tune_box_liq_sfc_fac = tune_box_liq_sfc_fac(jg)         ! tuning factor for near-surface reduction of liquid box width
      koe_input%loutput_qnx          = lcalculate_fsd                   ! qnx needed by ice FSD (see IF below)

      ! This should be consistent with the condition for lcalculate_ice_fsd in mo_nwp_cldcov_interface
      IF (atm_phy_nwp_config(jg)%lshallowconv_only .OR. atm_phy_nwp_config(jg)%lgrayzone_deepconv &
          & .OR. atm_phy_nwp_config(jg)%inwp_convection == 0) THEN
        koe_input%loutput_qnx=.FALSE.
      END IF
    ELSE ! Short init for eps perturbations
      ! This list has to be consistent in cld_koe_public
      koe_input%tune_box_liq     = tune_box_liq
      koe_input%tune_box_liq_asy = tune_box_liq_asy
      koe_input%tune_thicklayfac = tune_thicklayfac
    END IF

    CALL cldcov_koe_public_init(koe_input, koe_intern(jg),first_init)

    !$ACC ENTER DATA CREATE(koe_intern(jg:jg))
    !$ACC UPDATE DEVICE(koe_intern(jg:jg)) ASYNC(1) ! This updates all components of koe_intern as they are statically allocated. If koe_intern is not constant then additional pragmas in mo_nwp_cldcov_interface and/or mo_cldcov_koe are necessary.

  END SUBROUTINE nwp_cldcov_koe_driver_init


  !!
  !! Run routine
  !! called during time loop in mo_nwp_cldcov_interface
  !!
  SUBROUTINE nwp_cldcov_koe_driver(patch, diag, prog, prog_rcf, prm_diag, &
      &                            metrics, lacc, i_startidx, i_endidx,   &
      &                            linit, dtime, prm_nwp_tend, pt_qni,    &
      &                            tfac, lstratocumulus, qx_conv, jb)

    TYPE(t_patch), INTENT(IN) :: patch
    TYPE(t_nh_diag), TARGET, INTENT(INOUT) :: diag                    !< diagnostic variables
    TYPE(t_nh_prog), TARGET, INTENT(INOUT) :: prog                    !< the prognostic variables
    TYPE(t_nh_prog), TARGET, INTENT(INOUT) :: prog_rcf                !< prognostic variables red. calling frequency
    TYPE(t_nwp_phy_tend),TARGET,INTENT(INOUT) :: prm_nwp_tend         !< physics tendencies
    TYPE(t_nwp_phy_diag), INTENT(INOUT) :: prm_diag                   !< physics diagnostics
    TYPE(t_nh_metrics), INTENT(IN) :: metrics                         !< metric variables
    LOGICAL, OPTIONAL, INTENT(IN) :: lacc                             !< parameter to prevent openacc during init
    INTEGER, INTENT(IN) :: jb                                         !< block index
    INTEGER, INTENT(IN) :: i_startidx, i_endidx                       !< start and end index of nproma loop (jc)
    LOGICAL, INTENT(IN) :: linit                                      !< .TRUE. if initialization call (if called before initial slow phys call)
    REAL(wp), INTENT(IN) :: dtime                                     !< fast physics time step
    REAL(wp), DIMENSION(:,:), CONTIGUOUS, POINTER :: pt_qni           !< cloud ice number pointer
    REAL(wp), DIMENSION(:,:), TARGET, INTENT(IN) :: tfac              !< ratio liquid/(liquid+ice)
    LOGICAL,  DIMENSION(:),   TARGET, INTENT(INOUT) :: lstratocumulus !< Output for FSD calculation
    REAL(wp), DIMENSION(:,:), TARGET, INTENT(INOUT) :: qx_conv        !< Output for FSD calculation
    ! Local variables
    TYPE(t_cldcov_koe_variables) :: koe_variables                     !< granule type for tunrime variables
    INTEGER :: jg                                                     !< loop index, Domain
    LOGICAL :: lzacc

    jg = patch%id

    CALL set_acc_host_or_device(lzacc, lacc)

    ! Fill variables into granule variables type (koe_variables)
    koe_variables%kidia = i_startidx
    koe_variables%kfdia = i_endidx
    koe_variables%klon = nproma
    koe_variables%kstart = kstart_moist(jg)
    koe_variables%klev = patch%nlev
    koe_variables%linit = linit
    koe_variables%dtime = dtime
    koe_variables%tt => diag%temp(:,:,jb)
    koe_variables%pp => diag%pres(:,:,jb)
    koe_variables%pgeo => metrics%geopot_agl(:,:,jb)
    koe_variables%deltaz => metrics%ddqz_z_full(:,:,jb)
    koe_variables%rho => prog%rho(:,:,jb)
    koe_variables%rcld => prm_diag%rcld(:,:,jb)
    koe_variables%cloud_num => prm_diag%cloud_num(:,jb)
    koe_variables%ktype => prm_diag%ktype(:,jb)
    koe_variables%kcinv => prm_diag%k_inversion(:,jb)
    koe_variables%peis => prm_diag%conv_eis(:,jb)
    koe_variables%fac_ccqc => prm_diag%fac_ccqc(:,jb)
    koe_variables%pmfude_rate => prm_diag%con_udd(:,:,jb,3)
    koe_variables%plu => prm_diag%con_udd(:,:,jb,7)
    koe_variables%pcore => prm_diag%con_udd(:,:,jb,8)
    koe_variables%rhoc_tend => prm_nwp_tend%ddt_tracer_pconv(:,:,jb,iqc)
    koe_variables%qv => prog_rcf%tracer(:,:,jb,iqv)
    koe_variables%qc => prog_rcf%tracer(:,:,jb,iqc)
    koe_variables%qi => prog_rcf%tracer(:,:,jb,iqi)
    koe_variables%qni => pt_qni
    koe_variables%qs => prog_rcf%tracer(:,:,jb,iqs)
    koe_variables%lacc = lzacc
    koe_variables%ttend_clcov => prm_nwp_tend%ddt_temp_clcov(:,:,jb)
    koe_variables%tfac => tfac
    koe_variables%cc_tot => prm_diag%clc(:,:,jb)
    koe_variables%qv_tot => prm_diag%tot_cld(:,:,jb,iqv)
    koe_variables%qc_tot => prm_diag%tot_cld(:,:,jb,iqc)
    koe_variables%qc_sgs => prm_diag%qc_sgs(:,:,jb)
    koe_variables%qi_tot => prm_diag%tot_cld(:,:,jb,iqi)
    koe_variables%lstratocumulus => lstratocumulus
    koe_variables%qx_conv => qx_conv

    CALL cldcov_koe_public(        &
        & koe_intern=koe_intern(jg),   & !< in
        & koe_variables=koe_variables)   !< inout

  END SUBROUTINE nwp_cldcov_koe_driver

END MODULE mo_nwp_cldcov_koe_driver
