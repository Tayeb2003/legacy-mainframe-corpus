! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Fortran counterparts of the ICON configuration mirror types in icon_config.hpp.
! One BIND(C) type per ICON config; filled by explicit copy in mo_ragnarok_support.f90.

MODULE mo_ragnarok_f2c_config
  USE mo_ragnarok_f2c_basic_types, ONLY: wp
  USE ISO_C_BINDING, ONLY: c_int, c_bool
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: t_f2c_turb_vdiff_config
  PUBLIC :: t_f2c_aes_phy_config
  PUBLIC :: t_f2c_cloud_mig_config
  PUBLIC :: t_f2c_tracer_config

  ! mirror of t_vdiff_config (mo_turb_vdiff_config.f90) in its declaration order;
  ! layout must match TurbVdiffConfig in icon_config.hpp
  TYPE, BIND(c) :: t_f2c_turb_vdiff_config
    LOGICAL(c_bool) :: lsfc_mom_flux
    LOGICAL(c_bool) :: lsfc_heat_flux
    REAL(wp) :: pr0
    REAL(wp) :: f_tau0
    REAL(wp) :: f_theta0
    REAL(wp) :: f_tau_limit_fraction
    REAL(wp) :: f_theta_limit_fraction
    REAL(wp) :: f_tau_decay
    REAL(wp) :: f_theta_decay
    REAL(wp) :: ek_ep_ratio_stable
    REAL(wp) :: ek_ep_ratio_unstable
    REAL(wp) :: c_f
    REAL(wp) :: c_n
    REAL(wp) :: c_e
    REAL(wp) :: wmc
    REAL(wp) :: fsl
    REAL(wp) :: fbl
    REAL(wp) :: lmix_max
    REAL(wp) :: z0m_min
    REAL(wp) :: z0m_ice
    REAL(wp) :: z0m_oce
    INTEGER(c_int) :: turb
    LOGICAL(c_bool) :: use_tmx
    INTEGER(c_int) :: solver_type
    INTEGER(c_int) :: energy_type
    REAL(wp) :: dissipation_factor
    LOGICAL(c_bool) :: use_louis
    LOGICAL(c_bool) :: use_louis_land
    LOGICAL(c_bool) :: use_louis_ice
    REAL(wp) :: louis_constant_b
    LOGICAL(c_bool) :: use_km_const
    REAL(wp) :: km_const
    LOGICAL(c_bool) :: use_scale_turb_energy_flux
    REAL(wp) :: scale_turb_energy_flux
    REAL(wp) :: smag_constant
    REAL(wp) :: turb_prandtl
    REAL(wp) :: rturb_prandtl
    REAL(wp) :: km_min
    REAL(wp) :: max_turb_scale
    REAL(wp) :: min_sfc_wind
    REAL(wp) :: wind_g
    LOGICAL(c_bool) :: lcuda_graph_vdf
  END TYPE t_f2c_turb_vdiff_config

  ! mig-relevant subset of t_aes_phy_config (mo_aes_phy_config.f90) in its
  ! declaration order; layout must match AesPhyConfig in icon_config.hpp;
  ! jks_cloudy is 0-based
  TYPE, BIND(c) :: t_f2c_aes_phy_config
    INTEGER(c_int) :: fc_mig
    INTEGER(c_int) :: jks_cloudy
  END TYPE t_f2c_aes_phy_config

  ! mirror of t_cloud_mig_config (mo_cloud_mig_types.f90);
  ! layout must match CloudMigConfig in icon_config.hpp
  TYPE, BIND(c) :: t_f2c_cloud_mig_config
    REAL(wp) :: cia  ! control ice amount: scales the graupel ice sticking efficiency
  END TYPE t_f2c_cloud_mig_config

  ! tracer indices of mo_run_config (no ICON type behind them: global scalars);
  ! layout must match TracerConfig in icon_config.hpp;
  ! ids are 0-based, an unset id (0 in ICON) becomes -1
  TYPE, BIND(c) :: t_f2c_tracer_config
    INTEGER(c_int) :: ntracer
    INTEGER(c_int) :: iqv
    INTEGER(c_int) :: iqc
    INTEGER(c_int) :: iqi
    INTEGER(c_int) :: iqr
    INTEGER(c_int) :: iqs
    INTEGER(c_int) :: iqg
    INTEGER(c_int) :: iqnc
    INTEGER(c_int) :: iqni
    INTEGER(c_int) :: iqt
    INTEGER(c_int) :: ico2
  END TYPE t_f2c_tracer_config

END MODULE mo_ragnarok_f2c_config
