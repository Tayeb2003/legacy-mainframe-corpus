! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!
! ---------------------------------------------------------------
! The Koehler cloud cover scheme (cldcov_koe) is separated from
! ICON as a granule. This module is the entrypoint of the granule.
! Detailed information at:
! https://docs.icon-model.org/contribute/guidelines/contribution_guidelines.html
!     -> ICON Granules - Structure and Components
!
! Structure of the Granule:
!           mo_nwp_cldcov_interface
!           mo_nwp_cldcov_koe_driver
! --------> mo_cldcov_koe_public <------- This Module
!           mo_cldcov_koe
!           mo_cldcov_koe_types
!----------------------------------------------------------------

MODULE mo_cldcov_koe_public

  ! granule internal
  USE mo_cldcov_koe_types, ONLY: t_cldcov_koe_input, t_cldcov_koe_variables
  USE mo_cldcov_koe,       ONLY: cldcov_koe, cldcov_koe_init

  IMPLICIT NONE

  PRIVATE

  ! Public interface, only the following should be used by driver routines:
  PUBLIC :: t_cldcov_koe_input, t_cldcov_koe_variables !< Granule types
  PUBLIC :: cldcov_koe_public_init, cldcov_koe_public  !< Granule procedures

CONTAINS

  SUBROUTINE cldcov_koe_public_init(koe_input, koe_intern,first_init)
    TYPE(t_cldcov_koe_input), INTENT(IN) :: koe_input
    TYPE(t_cldcov_koe_input), INTENT(INOUT) :: koe_intern
    LOGICAL, INTENT(IN) :: first_init

    CALL cldcov_koe_init(koe_input, koe_intern,first_init)

  END SUBROUTINE cldcov_koe_public_init


  SUBROUTINE cldcov_koe_public(koe_intern, koe_variables)
    TYPE(t_cldcov_koe_input), INTENT(IN) :: koe_intern           !< constants & configure state
    TYPE(t_cldcov_koe_variables), INTENT(INOUT) :: koe_variables !< granule type for runtime variables

    CALL cldcov_koe(                              &
        &  kidia=koe_variables%kidia,             & !< in:    horizonal begin index
        &  kfdia=koe_variables%kfdia,             & !< in:    horizonal end index
        &  klon=koe_variables%klon,               & !< in:    horiz. vector length
        &  kstart=koe_variables%kstart,           & !< in:    vert. vector length
        &  klev=koe_variables%klev,               & !< in:    vert. vector length
        &  koe_config=koe_intern,                 & !< in:    configuration state (intern type)
        &  linit=koe_variables%linit,             & !< in:    .TRUE. if fields from turbulence are not yet available
        &  dtime=koe_variables%dtime,             & !< in:    fast physics time step
        &  tt=koe_variables%tt,                   & !< in:    temperature at full levels
        &  pp=koe_variables%pp,                   & !< in:    pressure at full levels
        &  pgeo=koe_variables%pgeo,               & !< in:    geopotential height
        &  deltaz=koe_variables%deltaz,           & !< in:    half level height (m)
        &  rho=koe_variables%rho,                 & !< in:    densitry (kg m-3)
        &  rcld=koe_variables%rcld,               & !< in:    standard deviation of saturation deficit [nproma x (nlev+1)]
        &  cloud_num=koe_variables%cloud_num,     & !< in:    cloud number concentration
        &  ktype=koe_variables%ktype,             & !< in:    convection type
        &  kcinv=koe_variables%kcinv,             & !< in:
        &  peis=koe_variables%peis,               & !< in:    estimated inversion strength
        &  fac_ccqc=koe_variables%fac_ccqc,       & !< in:    factor for CLC-QC relationship (for EPS perturbations)
        &  pmfude_rate=koe_variables%pmfude_rate, & !< in:    convective updraft detrainment rate
        &  plu=koe_variables%plu,                 & !< in:    updraft condensate
        &  pcore=koe_variables%pcore,             & !< in:    updraft core fraction
        &  rhoc_tend=koe_variables%rhoc_tend,     & !< in:    convective rho_c tendency
        &  qv=koe_variables%qv,                   & !< in:    spec. humidity
        &  qc=koe_variables%qc,                   & !< in:    cloud water
        &  qi=koe_variables%qi,                   & !< in:    cloud ice mass
        &  qni=koe_variables%qni,                 & !< in:    cloud ice number
        &  qs=koe_variables%qs,                   & !< in:    snow
        &  lacc=koe_variables%lacc,               & !< in:    openacc enabled
        &  ttend_clcov=koe_variables%ttend_clcov, & !< out:   temp tendency from sgs condensation
        &  tfac=koe_variables%tfac,               & !< in:    ratio liquid/(liquid+ice)
        &  cc_tot=koe_variables%cc_tot,           & !< out:   cloud cover
        &  qv_tot=koe_variables%qv_tot,           & !< out:   water vapor
        &  qc_tot=koe_variables%qc_tot,           & !< out:   clw      -"-
        &  qc_sgs=koe_variables%qc_sgs,           & !< inout: sgs clw from RH scheme
        &  qi_tot=koe_variables%qi_tot,           & !< out:   cloud ice -"-
        &  lstratocumulus=koe_variables%lstratocumulus, & !< out: stratocumulus index for fsd calculation
        &  qx_conv=koe_variables%qx_conv          & !< out:   ratio of detrained condensate for fsd calculation
        &  )

  END SUBROUTINE cldcov_koe_public

END MODULE mo_cldcov_koe_public
