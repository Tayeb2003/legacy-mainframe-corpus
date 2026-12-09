! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! ---------------------------------------------------------------
! This module contains the derived types /structures for cloud
! cover koe scheme (cldcov_koe)
!
! The Koehler cloud cover scheme (cldcov_koe) is separated from
! ICON as a granule. Detailed information at:
! https://docs.icon-model.org/contribute/guidelines/contribution_guidelines.html
!     -> ICON Granules - Structure and Components
!
! Structure of the Granule:
!           mo_nwp_cldcov_interface
!           mo_nwp_cldcov_koe_driver
!           mo_cldcov_koe_public
!           mo_cldcov_koe
! --------> mo_cldcov_koe_types <------- This Module
!----------------------------------------------------------------

MODULE mo_cldcov_koe_types

  ! common granule infrastructure
  USE mo_granules_kind,      ONLY: wp, vp

  IMPLICIT NONE

  PUBLIC :: t_cldcov_koe_input
  PUBLIC :: t_cldcov_koe_variables

  ! koe internal derived type to disentangle constants from ICON main code
  TYPE t_cldcov_koe_input
    ! configuration
    LOGICAL :: lsgs_cond             !< subgrid-scale condensation
    LOGICAL :: l_addsnow             !< Include snow clouds
    INTEGER :: icpl_turb_clc         !< Mode of coupling between turbulence and cloud cover (1: strong dependency, 2: weak dependency)
    LOGICAL :: loutput_strato        !< provide stratocumulus index output
    LOGICAL :: loutput_qnx           !< provide detrained partiction output
    INTEGER :: itype_icecloud_diag   !< Options for ice clouds in cloud cover scheme
    !
    ! tuning parameters
    REAL(wp) :: tune_box_liq         !< Box width for liquid clouds assumed in the cloud cover scheme
    REAL(wp) :: tune_box_liq_asy     !< Asymmetry factor liquid cloud parameterization
    REAL(wp) :: tune_thicklayfac     !< Factor for increasing the box width in case of thick model layers
    REAL(wp) :: tune_sgsclifac       !< Scaling factor for subgrid-scale contribution to diagnosed cloud ice
    REAL(wp) :: allow_overcast       !< Tuning factor for steeper dependence CLC(RH)
    REAL(wp) :: tune_sc_eis          !< [K] critical threshold for lower tropospheric stability
    REAL(wp) :: tune_sc_invmin       !< [m] minimum inversion height used to define region with enhanced stratocumulus cloud cover
    REAL(wp) :: tune_sc_invmax       !< [m] maximum inversion height used to define region with enhanced stratocumulus cloud cover
    REAL(wp) :: tune_box_ice         !< Box width for ice clouds assumed in the cloud cover scheme
    REAL(wp) :: tune_cu_alfa         !< scaling factor for low cloud cover modification used for more U-shaped low cloud cover
    REAL(wp) :: tune_cu_cdnc         !< threshold cloud droplet number concentration for low cloud cover modification used for more U-shaped low cloud cover
    REAL(wp) :: tune_tau_shallow     !< Decay time scale for shallow convective anvils
    REAL(wp) :: tune_tau_mid         !< Decay time scale for mid-level convective anvils
    REAL(wp) :: tune_tau_deep        !< Decay time scale for deep convective anvils
    REAL(wp) :: tune_box_liq_sfc_fac !< tuning factor for near-surface reduction of liquid box width
    REAL(wp) :: zcldlim              !< threshold of cloud water/ice for cloud cover  (kg/kg)
    !
    ! parameters for ensemble perturbations
    REAL(wp) :: box_liq_sv           !< Box width scale for liquid cloud diagnostic
    REAL(wp) :: thicklayfac_sv       !< Factor for enhancing the box width for model layer thicknesses exceeding 150 m
    REAL(wp) :: box_liq_asy_sv       !< Asymmetry factor for liquid cloud cover diagnostic
  END TYPE t_cldcov_koe_input

  ! Note: For cloud cover koe following types are identical:
  !       - t_cldcov_koe_input
  !       - t_cldcov_koe_intern
  !       If those differ, then sepereate declaration of t_cldcov_koe_intern
  !       is necessary and follows here

  TYPE t_cldcov_koe_variables
    ! IN:
    INTEGER :: kidia                                            !< horizontal start index
    INTEGER :: kfdia                                            !< horizontal end   index
    INTEGER :: klon                                             !< horizontal dimension
    INTEGER :: kstart                                           !< vertical start index (turn off physics above)
    INTEGER :: klev                                             !< vertical dimension
    INTEGER, POINTER, CONTIGUOUS :: ktype(:) => NULL()          !< convection type
    INTEGER, POINTER, CONTIGUOUS :: kcinv(:) => NULL()          !< inversion height index
    REAL(wp) :: dtime                                           !< calling frequency
    REAL(wp), POINTER, CONTIGUOUS :: peis(:) => NULL()          !< estimated inversion strength
    REAL(wp), POINTER, CONTIGUOUS :: pp(:,:) => NULL()          !< full pressure (Pa)
    REAL(wp), POINTER, CONTIGUOUS :: pgeo(:,:) => NULL()        !< geopotential (above ground) (m2/s2)
    REAL(wp), POINTER, CONTIGUOUS :: deltaz(:,:) => NULL()      !< layer thickness (m)
    REAL(wp), POINTER, CONTIGUOUS :: rho(:,:) => NULL()         !< density (kg/m3)
    REAL(wp), POINTER, CONTIGUOUS :: tt(:,:) => NULL()          !< temperature (K)
    REAL(wp), POINTER, CONTIGUOUS :: qv(:,:) => NULL()          !< specific water vapor content (kg/kg)
    REAL(wp), POINTER, CONTIGUOUS :: qc(:,:) => NULL()          !< specific cloud water content (kg/kg)
    REAL(wp), POINTER, CONTIGUOUS :: qi(:,:) => NULL()          !< specific cloud ice content (kg/kg)
    REAL(wp), POINTER, CONTIGUOUS :: qs(:,:) => NULL()          !< specific snow content (kg/kg)
    REAL(wp), POINTER, CONTIGUOUS :: cloud_num(:) => NULL()     !< cloud droplet number
    REAL(wp), POINTER, CONTIGUOUS :: fac_ccqc(:) => NULL()      !< EPS perturbation factor for CLC-QC relationship
    REAL(wp), POINTER, CONTIGUOUS :: qni(:,:) => NULL()         !< specific cloud ice number (1/kg)
    REAL(wp), POINTER, CONTIGUOUS :: pmfude_rate(:,:) => NULL() !< convective updraft detrainment rate (kg/(m3*s))
    REAL(wp), POINTER, CONTIGUOUS :: plu(:,:) => NULL()         !< updraft condensate (kg/kg)
    REAL(wp), POINTER, CONTIGUOUS :: pcore(:,:) => NULL()       !< updraft core fraction (0-1)
    REAL(wp), POINTER, CONTIGUOUS :: rhoc_tend(:,:) => NULL()   !< convective rho_c tendency (kg/(m3*s))
    REAL(wp), POINTER, CONTIGUOUS :: tfac(:,:) => NULL()        !< ratio liquid/(liquid+ice)
    REAL(wp), POINTER, CONTIGUOUS :: rcld(:,:) => NULL()        !< standard deviation of saturation deficit [nproma x (nlev+1)]
    LOGICAL :: linit                                            !< init flag
    LOGICAL :: lacc                                             !< parameter to prevent openacc during init
    !
    ! INOUT:
    REAL(vp), POINTER, CONTIGUOUS :: qc_sgs(:,:) => NULL()      !< turbulent sub-grid scale QC (kg/kg)
    REAL(vp), POINTER, CONTIGUOUS :: ttend_clcov(:,:) => NULL() !< temperature tendency due to sgs condensation
    REAL(wp), POINTER, CONTIGUOUS :: cc_tot(:,:) => NULL()      !< cloud cover diagnostic
    REAL(wp), POINTER, CONTIGUOUS :: qv_tot(:,:) => NULL()      !< specific water vapor content diagnostic (kg/kg)
    REAL(wp), POINTER, CONTIGUOUS :: qc_tot(:,:) => NULL()      !< specific cloud water content diagnostic (kg/kg)
    REAL(wp), POINTER, CONTIGUOUS :: qi_tot(:,:) => NULL()      !< specific cloud ice content diagnostic (kg/kg)
    !
    ! OUT:
    LOGICAL,  POINTER, CONTIGUOUS :: lstratocumulus(:) => NULL()!< Stratocumulus index for FSD calculation
    REAL(wp), POINTER, CONTIGUOUS :: qx_conv(:,:) => NULL()     !< Detraiment partition for FSD calculation
  END TYPE t_cldcov_koe_variables

END MODULE mo_cldcov_koe_types
