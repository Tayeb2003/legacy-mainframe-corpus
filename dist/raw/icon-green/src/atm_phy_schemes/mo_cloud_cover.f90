! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Computation of cloud cover and grid mean cloud liquid water and cloud ice
!
! This routine takes information from turbulence, convection and grid-scale
! to produce cloud properties used in radiation (and microphysics).
!
! Possible future options
! - simple diagnostic (from turbulence, convection and grid scale)
! - prognostic total water variance AND prognostic ice

!----------------------------
#include "consistent_fma.inc"
!----------------------------

MODULE mo_cloud_cover

  USE mo_kind,           ONLY: wp, i4
  USE mo_cloud_diag,     ONLY: cloud_diag
  USE mo_cover_cosmo,    ONLY: cover_cosmo
  USE mo_impl_constants, ONLY: max_dom
  USE mo_fortran_tools,  ONLY: set_acc_host_or_device

  IMPLICIT NONE

  PRIVATE

  PUBLIC :: cloud_cover_config, cloud_cover_simple

  !  Cloud cover derived type with physics configuration options
  TYPE t_cloud_cover_config
    ! NOTE: Currently, all components of this type are statically allocated.
    !       If you want to introduce dynamically allocated components, please
    !       adjust the `$ACC UPDATE DEVICE(cloud_cover_config(jg:jg))` in mo_nwp_phy_init.
    !
    INTEGER(KIND=i4) :: icldscheme     ! cloud cover option
    REAL(KIND=wp) :: clc_diag          ! cloud cover at saturation
    REAL(KIND=wp) :: q_crit            ! critical value for normalized super-saturation
  END TYPE t_cloud_cover_config

  TYPE(t_cloud_cover_config) :: cloud_cover_config(max_dom)  ! This should be in interface module

CONTAINS

  SUBROUTINE cloud_cover_simple(     &
      & inwp_cldcover,               & ! in:    select case
      & kidia, kfdia, kstart, klev,  & ! in:    dimensions (turn off physics above kstart)
      & zcldlim,                     & ! in:    threshold of cloud water/ice
      & qv, qc, qi,                  & ! inout: prognostic cloud variables
      & lacc,                        & ! in:    parameter to prevent openacc during init
      & cc_tot, qv_tot, qc_tot, qi_tot)! out:   cloud output diagnostic

    INTEGER(KIND=i4), INTENT(IN) ::  &
        & inwp_cldcover,             & ! From mo_atm_phy_nwp_config. Decice which scheme.
        & kidia,                     & ! horizontal start index
        & kfdia,                     & ! horizontal end   index
        & kstart,                    & ! vertical start index (turn off physics above)
        & klev                         ! vertical dimension

    REAL(KIND=wp), INTENT(IN) :: zcldlim ! threshold of cloud water/ice for cloud cover (kg/kg)

    REAL(KIND=wp), DIMENSION(:,:), INTENT(IN) ::  &
        & qv,                        & ! specific water vapor content (kg/kg)
        & qc,                        & ! specific cloud water content (kg/kg)
        & qi                           ! specific cloud ice   content (kg/kg)

    LOGICAL, OPTIONAL, INTENT(IN) :: lacc ! parameter to prevent openacc during init

    REAL(KIND=wp), DIMENSION(:,:), INTENT(INOUT) ::   &
        & cc_tot,                    & ! cloud cover diagnostic
        & qv_tot,                    & ! specific water vapor content diagnostic (kg/kg)
        & qc_tot,                    & ! specific cloud water content diagnostic (kg/kg)
        & qi_tot                       ! specific cloud ice   content diagnostic (kg/kg)

    LOGICAL :: lzacc
    INTEGER(KIND=i4) :: jl, jk

    CALL set_acc_host_or_device(lzacc, lacc)
    !$ACC PARALLEL IF(lzacc) DEFAULT(PRESENT) ASYNC(1)

    SELECT CASE (inwp_cldcover)
      !-----------------------------------------------------------------------
    CASE (0) ! cloud_cover_off
      !$ACC LOOP SEQ
      DO jk = kstart,klev
        !$ACC LOOP GANG(STATIC: 1) VECTOR
        DO jl = kidia,kfdia
          qc_tot(jl,jk) = 0.0_wp
          qi_tot(jl,jk) = 0.0_wp
          cc_tot(jl,jk) = 0.0_wp
        END DO
      END DO

      !-----------------------------------------------------------------------
    CASE (5) ! cloud_cover_gridscale
      !$ACC LOOP SEQ
      DO jk = kstart,klev
        !$ACC LOOP GANG(STATIC: 1) VECTOR
        DO jl = kidia,kfdia
          IF (qc(jl,jk) + qi(jl,jk) > zcldlim) THEN
            cc_tot(jl,jk) = 1.0_wp
          ELSE
            cc_tot(jl,jk) = 0.0_wp
          END IF
          qc_tot(jl,jk) = qc(jl,jk)
          qi_tot(jl,jk) = qi(jl,jk)
        END DO
      END DO
    END SELECT !inwp_cldcover

    !$ACC END PARALLEL
    !$ACC WAIT(1)

  END SUBROUTINE cloud_cover_simple


END MODULE mo_cloud_cover
