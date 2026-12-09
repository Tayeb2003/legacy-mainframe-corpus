! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!
!  Calculation of regime-dependent condensate variability, expressed
!  as fractional standard deviation (stddev/mean) of liquid/ice
!  condensate.
!
!  Liquid and ice FSD are calculated separately. Current default for
!  mixed phase is to use a mass-weighted average of ice and liquid FSD.
!
!  Note on fsd_gridlen parameter:
!  ICON is tuned at all resolutions to expect an FSD value of 1 for a reasonable
!  TOA radiation balance, even though observations suggest that at higher resolution
!  there should be less subgrid-scale heterogeneity left (and FSD should get smaller)
!  Here, a fixed gridlen/resolution is chosen to "tune" the FSD parameterization to
!  maintain an average FSD value of around 1 globally, to maintain the tuned TOA
!  radiation balance. Hence this parameter is set in the radiation namelist, rather
!  than taken from the actual ICON grid resolution.
!
!  Relevant publications:
!  Ahlgrimm and Forbes 2016 QJRMS 10.1002/qj.2783
!  Ahlgrimm and Forbes 2017 QJRMS 10.1002/qj.3178
!
!-------------------------------------------------------------------------
MODULE mo_fsd

  USE mo_kind,                  ONLY: wp, vp, rp, i4

  IMPLICIT NONE

  PRIVATE

  PUBLIC :: calculate_fsd_mod

CONTAINS

  SUBROUTINE calculate_fsd_mod( &
      & kidia, kfdia, klon, kstart, klev, & ! in:    dimensions (turn off physics above kstart)
      & lacc, &                             ! in:    parameter to prevent openacc during init
      & lcalculate_ice_fsd, &               ! in:    whether ice FSD is to be calculated
      & deltaz, &                           ! in:    layer thickness
      & qv, qi, &                           ! in:    prognostic cloud variables
      & fsd_background, &                   ! in:    default FSD value
      & fsd_gridlen, &                      ! in:    assumed horizontal grid spacing in km
      & cc_tot, qv_tot, qc_tot, qi_tot, &   ! in:    cloud output diagnostic
      & qx_conv,stratocumulus, &            ! in:    convective condensate
      & zcldlim, &                          !< in:    threshold of cloud water/ice
      & fsd)                                ! out:   fractional standard deviation

    !! Subroutine arguments:
    !! --------------------

    INTEGER(KIND=i4), INTENT(IN) ::  &
        & kidia, &  ! horizontal start index
        & kfdia, &  ! horizontal end   index
        & klon, &   ! horizontal dimension
        & kstart, & ! vertical start index (turn off physics above)
        & klev      ! vertical dimension
    LOGICAL, INTENT(IN) :: lacc !parameter to prevent openacc during init

    REAL(KIND=wp), DIMENSION(klon,klev), INTENT(IN) ::  &
        & deltaz, & ! layer thickness                               (m)
        & qv, &     ! specific water vapor content                  (kg/kg)
        & qi, &     ! specific cloud ice   content                  (kg/kg)
        & cc_tot, & ! cloud cover diagnostic
        & qv_tot, & ! specific water vapor content diagnostic       (kg/kg)
        & qc_tot, & ! specific cloud water content diagnostic       (kg/kg)
        & qi_tot, & ! specific cloud ice   content diagnostic       (kg/kg)
        & qx_conv   ! sum of qi_conv and qc_conv from cover_koe     (kg/kg)

    REAL(KIND=rp), INTENT(IN) ::  &
        & fsd_background       ! default FSD value
    REAL(KIND=wp), INTENT(IN) ::  &
        & fsd_gridlen          ! assumed horizontal grid spacing in km
    REAL(KIND=wp), INTENT(IN) ::  &
        & zcldlim              !< threshold of cloud water/ice for cloud cover  (kg/kg)

    REAL(KIND=wp), DIMENSION(klon,klev), INTENT(INOUT) ::   &
        & fsd                  ! fractional standard deviation                 (unitless)

    LOGICAL, INTENT(IN) :: lcalculate_ice_fsd !whether ice FSD is to be calculated
    !! only possible if deep conv param is active
    LOGICAL, INTENT(IN), DIMENSION(klon) :: stratocumulus

    !----------------------------------------------------------------------------------
    ! LOCAL VARIABLES AND PARAMETERS

    INTEGER(KIND=i4) :: jl, jk

    REAL(KIND=wp) :: zphic, zfracsdc
    REAL(KIND=wp) :: zphip1, zphip2, zphip3, zqtot
    REAL(KIND=wp) :: zdelz              ! Layer thickness in km
    REAL(KIND=wp) :: zphi               ! Factor to account for layer thickness and total water in ice FSD calculation
    REAL(KIND=wp) :: zliqf              ! Final cloud liquid at end of cloudsc
    REAL(KIND=wp) :: zicef              ! Final cloud ice at end of cloudsc
    REAL(KIND=wp) :: zlfsd              ! Liquid condensate FSD
    REAL(KIND=wp) :: zifsd              ! Ice condensate FSD
    REAL(KIND=wp) :: zanew              ! Modified cloud fraction for liquid FSD (avoiding very small cloud fractions)
    REAL(KIND=wp) :: zifsdback          ! Background ice FSD dependent on model grid scale

    REAL(KIND=wp), DIMENSION(klon,klev) :: &
        & zratfsd ! detrainment ratio                             (unitless)
    REAL(KIND=wp), DIMENSION(klon) ::  &
        & zsc_top, qsum_col
    !-------------------------------------------------------------------------

    REAL(KIND=wp), PARAMETER :: ZR12=1.3_wp ! Factor accounting for parameterized along-track variability being an
    ! underestimate of the true area variability. 1.3 taken from Hill et al. 2015
    REAL(KIND=wp), PARAMETER :: zu1=0.446585_wp !Parameters used in background ice FSD calculation
    REAL(KIND=wp), PARAMETER :: zu2=0.308061_wp
    REAL(KIND=wp), PARAMETER :: zu3=0.395736_wp
    REAL(KIND=wp), PARAMETER :: zu4=-0.744527_wp

    !$ACC DATA &
    !$ACC   CREATE(zphic, zfracsdc, zphip1, zphip2, zphip3, zqtot, zdelz, zphi, zliqf) &
    !$ACC   CREATE(zicef, zlfsd, zifsd, zanew, zifsdback, ZR12, zu1, zu2, zu3, zu4, zratfsd) &
    !$ACC   CREATE(zsc_top, qsum_col) &
    !$ACC   IF(lacc)

    ! Calculate the detrainment ratio for FSD: ratio of detrained condensate mass to total
    ! condensate mass within the grid cell.

    IF (lcalculate_ice_fsd) THEN
      !$ACC PARALLEL IF(lacc) DEFAULT(PRESENT) ASYNC(1)
      !$ACC LOOP GANG(STATIC: 1) VECTOR
      DO jl = kidia,kfdia
        qsum_col(jl) = 0._wp
      END DO

      !$ACC LOOP SEQ
      DO jk = kstart,klev
        !$ACC LOOP GANG(STATIC: 1) VECTOR
        DO jl = kidia,kfdia
          qsum_col(jl) = qsum_col(jl) + qc_tot(jl,jk) + qi_tot(jl,jk)
          zratfsd(jl,jk) = 0._wp
        END DO
      END DO

      ! Only calculate ratio if sufficient mass is in the grid box
      !$ACC LOOP SEQ
      DO jk = kstart,klev
        !$ACC LOOP GANG(STATIC: 1) VECTOR
        DO jl = kidia,kfdia
          IF (qc_tot(jl,jk) + qi_tot(jl,jk) > zcldlim) THEN
            !Note: the definition of the detrainment ratio here is no longer identical
            !to the definition described in Ahlgrimm et al. 2017, which was developed
            !with the prognostic cloud scheme of the IFS in mind. The additional exponent
            !in the new expression ensures that the detrainment ratio covers a similar
            !range of values in ICON as the original expression does in the IFS.
            zratfsd(jl,jk)=((qx_conv(jl,jk)) / qsum_col(jl))**0.4_wp
            !safety - ratio between 0 and 1
            zratfsd(jl,jk)=MAX(0.0_wp,MIN(1.0_wp,zratfsd(jl,jk)))
          END IF
        END DO
      END DO
      !$ACC END PARALLEL
    END IF


    !$ACC PARALLEL IF(lacc) DEFAULT(PRESENT) ASYNC(1)
    !$ACC LOOP GANG VECTOR COLLAPSE(2)
    DO jk = 1,klev
      DO jl = kidia,kfdia
        fsd(jl,jk)=fsd_background
      END DO
    END DO
    !$ACC END PARALLEL

    !$ACC PARALLEL IF(lacc) DEFAULT(PRESENT) ASYNC(1)
    !$ACC LOOP GANG VECTOR COLLAPSE(2) PRIVATE(zqtot, zlfsd, zliqf, zphip1, zphip2) &
    !$ACC   PRIVATE(zphip3, zanew, zphic, zfracsdc, zifsd, zicef, zifsdback, zdelz, zphi)
    DO jk = kstart,klev
      DO jl = kidia,kfdia

        ! Total water (vapour+liquid+ice) in g/kg
        zqtot = MIN((qv_tot(jl,jk) + qc_tot(jl,jk) + qi_tot(jl,jk)) * 1000._wp,30._wp)

        ! Liquid FSD calculation
        !-----------------------------------
        zlfsd=fsd_background
        zliqf=0._wp
        ! only calculate if liquid is present
        IF (qc_tot(jl,jk) > zcldlim) THEN
          zliqf=qc_tot(jl,jk) / (qi_tot(jl,jk) + qc_tot(jl,jk))
          !Note: the expression for the a1 parameter (here zphip1)
          !in Ahlgrimm et al. 2016 has been modified to a 3rd order
          !polynomial with parameters differing from the paper publication.
          zphip1=.2_wp + .01_wp * zqtot + .0027_wp * zqtot**2 - .00008_wp * zqtot**3
          zphip2 = zphip1 - 0.2_wp
          zphip3 = 0.123_wp * EXP(-zphip1 * 0.55_wp)
          !cut off very low cloud fraction at 0.1  to avoid very low FSD values
          zanew=MAX(cc_tot(jl,jk),0.1_wp) ! cut off very low cloud fraction to avoid

          ! Autoconversion enhancement factor from Boutle et al. 2013
          zphic = (fsd_gridlen * zanew)**(1._wp / 3._wp) * &
              &  ((zphip3 * fsd_gridlen * zanew)**1.5_wp + 3._wp * zphip3)**(-0.17_wp)

          ! Fractional standard deviation for cloud condensate
          zfracsdc = (zphip1 - zphip2 * zanew) * zphic

          ! Unique value when essentially no cloud edges
          !IF (cc_tot(jl,jk) > 0.95_wp) zfracsdc = 0.17_wp*zphic
          IF (stratocumulus(jl) .OR. cc_tot(jl,jk) > 0.95_wp) zfracsdc = 0.17_wp * zphic

          ! multiply by 1D-to-2D variability enhancement factor
          zlfsd=zr12 * zfracsdc
        END IF

        ! Ice FSD calculation
        !-----------------------------------
        zifsd=fsd_background
        zicef=0._wp
        IF (lcalculate_ice_fsd .AND. qi_tot(jl,jk) > zcldlim) THEN
          zicef=qi_tot(jl,jk) / (qi_tot(jl,jk) + qc_tot(jl,jk))
          zifsdback=zu1 * fsd_gridlen**(1._wp / 3._wp) * ((zu2 * fsd_gridlen)**zu3 + 1._wp)**ZU4

          !param updated in Sept 2017.
          zqtot = max(min((qv(jl,jk) + qi(jl,jk)) * 1000._wp,30._wp),0.00001_wp)
          zdelz =deltaz(jl,jk) * 0.001_wp  !layer thickness in km
          zdelz=max(min(zdelz,.5_wp),.001_wp)
          zphi=(zdelz / .24_wp)**.11_wp * (zqtot / 10._wp)**.03_wp

          IF (cc_tot(jl,jk) > 0.95_wp) THEN !treat as overcast
            zifsd=zifsdback * zphi
            !add detrainment enhancement, multiply by 1D-to-2D enhancement factor
            zifsd=zr12 * (zifsd + zratfsd(jl,jk) * 1.5_wp)
          ELSE IF (cc_tot(jl,jk) > 0.001_wp .AND. cc_tot(jl,jk) <= 0.95_wp) THEN
            zifsd=zifsdback * zphi * 1.5_wp
            !add detrainment enhancement, multiply by 1D-to-2D enhancement factor
            zifsd=zr12 * (zifsd + zratfsd(jl,jk) * 1.5_wp)
          END IF
        END IF

        ! Assign liquid or ice FSD based on liquid fraction.
        ! In all other cases, the default_fsd remains set
        ! This is where the choice for mixed-phase clouds may be altered

        ! Option 1: mass weighted average of liquid and ice FSD
        IF (qi_tot(jl,jk) + qc_tot(jl,jk) > zcldlim) THEN
          fsd(jl,jk)=zicef * zifsd + zliqf * zlfsd
        END IF

        ! Option 2: Any cell with ice in it gets the ice FSD, and
        ! any cell with liquid but without ice gets the liquid FSD.
        !IF (zicef .GT. zcldlim ) THEN
        !   fsd(jl,jk)=zifsd
        !ENDIF
        !IF (zliqf .gt. 0._wp .AND. zicef .le. zcldlim) THEN
        !   fsd(jl,jk)=zlfsd
        !ENDIF

        ! Consistent with limits of possible FSD [0.1,3.575] in
        ! lookup tables for Gamma/Log-normal functions in ecRad.
        fsd(jl,jk)=MIN(MAX(0.1_wp,fsd(jl,jk)),3.575_wp)

      END DO
    END DO
    !$ACC END PARALLEL
    !$ACC END DATA

  END SUBROUTINE calculate_fsd_mod

END MODULE mo_fsd
