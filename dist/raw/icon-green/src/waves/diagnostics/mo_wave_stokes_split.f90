! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Computes the surface Stokes drift as per Kenyon (1969).
! Optionally computes Stokes depth profile using either full spectral information
! or a Philips parametrisation
!
! This module computes the windsea and swell components to the Stokes drift
! separately using the swell mask.

!----------------------------
#include "omp_definitions.inc"
!----------------------------

MODULE mo_wave_stokes_split
  USE mo_kind,                ONLY: wp
  USE mo_model_domain,        ONLY: t_patch
  USE mo_wave_config,         ONLY: t_wave_config
  USE mo_wave_types,          ONLY: t_wesd
  USE mo_impl_constants,      ONLY: min_rlcell_int
  USE mo_loopindices,         ONLY: get_indices_c
  USE mo_physical_constants,  ONLY: grav
  USE mo_math_constants,      ONLY: pi2
  USE mo_parallel_config,     ONLY: nproma
  USE mo_fortran_tools,       ONLY: init
  USE mo_wave_constants,      ONLY: EPS1


  IMPLICIT NONE

  PRIVATE

  CHARACTER(LEN=*), PARAMETER :: modname = 'mo_wave_stokes_split'

  PUBLIC :: stokes_drift_split
  PUBLIC :: stokes_profile_spectrum_split
  PUBLIC :: stokes_profile_breivik_split

CONTAINS

  !>
  !! Calculation of Stokes drift components
  !!
  !! Adaptation of WAM 4.5 code of the subroutine STOKES_DRIFT
  !! developed by M.REISTAD, O.SAETRA, and H.GUNTHER
  !!
  !! References:
  !! Kern E. Kenyon, JGR, Vol 74 NO 28, 1969
  !! O. Breivik, J.-R. Bidlot & P. Janssen, 2016 (high-frequency tail)
  !!
  SUBROUTINE stokes_drift_split(p_patch, wave_config, wave_num_c, depth, wesd, mask,      &
  &                             u_stokes_swell, v_stokes_swell, u_stokes_sea, v_stokes_sea)

    CHARACTER(len=*), PARAMETER ::  &
      &  routine = modname//':stokes_drift_split'

    TYPE(t_patch),               INTENT(IN)    :: p_patch
    TYPE(t_wave_config), TARGET, INTENT(IN)    :: wave_config
    REAL(wp),                    INTENT(IN)    :: wave_num_c(:,:,:)  !< wave number (1/m)
    REAL(wp),                    INTENT(IN)    :: depth(:,:)
    TYPE(t_wesd),                INTENT(IN)    :: wesd(:)            !< energy spectral bins
    INTEGER,                     INTENT(IN)    :: mask(:,:,:,:)
    REAL(wp),                    INTENT(INOUT) :: u_stokes_swell(:,:)
    REAL(wp),                    INTENT(INOUT) :: v_stokes_swell(:,:)
    REAL(wp),                    INTENT(INOUT) :: u_stokes_sea(:,:)
    REAL(wp),                    INTENT(INOUT) :: v_stokes_sea(:,:)

    TYPE(t_wave_config), POINTER :: wc => NULL()

    REAL(wp) :: ak, akd, fact, const_tail
    REAL(wp) :: si(nproma), ci(nproma), si1(nproma), ci1(nproma)

    INTEGER  :: i_rlstart, i_rlend, i_startblk, i_endblk
    INTEGER  :: i_startidx, i_endidx
    INTEGER  :: jc,jb,jf,jd

    wc => wave_config

    const_tail = 2._wp*wc%DELTH*( pi2*wc%freqs(wc%nfreqs) )**4/(pi2*grav)

    i_rlstart  = 1
    i_rlend    = min_rlcell_int
    i_startblk = p_patch%cells%start_block(i_rlstart)
    i_endblk   = p_patch%cells%end_block(i_rlend)

!$OMP PARALLEL
    CALL init(u_stokes_swell, lacc=.FALSE.)
    CALL init(v_stokes_swell, lacc=.FALSE.)
    CALL init(u_stokes_sea,   lacc=.FALSE.)
    CALL init(v_stokes_sea,   lacc=.FALSE.)
!$OMP BARRIER
!$OMP DO PRIVATE(jb,jc,jf,jd,i_startidx,i_endidx,ak,akd,si,ci,si1,ci1,fact) ICON_OMP_DEFAULT_SCHEDULE
    DO jb = i_startblk, i_endblk
      CALL get_indices_c( p_patch, jb, i_startblk, i_endblk,         &
           &                 i_startidx, i_endidx, i_rlstart, i_rlend)

      ! initialisation of si, ci
      DO jc = i_startidx, i_endidx
        si(jc)  = 0._wp
        ci(jc)  = 0._wp
        si1(jc) = 0._wp
        ci1(jc) = 0._wp
      END DO

      freqs:DO jf = 1,wc%nfreqs
        DO jd = 1, wc%ndirs
          DO jc = i_startidx, i_endidx
            IF (mask(jc,jd,jf,jb)==1) THEN !swell components
              si(jc) = si(jc) + wesd(jf)%ptr(jc,jd,jb) * wc%sin_dir(jd)
              ci(jc) = ci(jc) + wesd(jf)%ptr(jc,jd,jb) * wc%cos_dir(jd)
            ELSE
              si1(jc) = si1(jc) + wesd(jf)%ptr(jc,jd,jb) * wc%sin_dir(jd)
              ci1(jc) = ci1(jc) + wesd(jf)%ptr(jc,jd,jb) * wc%cos_dir(jd)
            END IF
          END DO
        END DO

        DO jc = i_startidx, i_endidx
          ak = wave_num_c(jc,jf,jb)
          akd = ak * depth(jc,jb)
          fact = 2._wp*grav*ak**2/(pi2*wc%freqs(jf)*TANH(2._wp*akd)) * wc%DFIM(jf)
          si(jc) = fact * si(jc)
          ci(jc) = fact * ci(jc)
          si1(jc) = fact * si1(jc)
          ci1(jc) = fact * ci1(jc)
          u_stokes_swell(jc,jb) = u_stokes_swell(jc,jb) + si(jc)
          v_stokes_swell(jc,jb) = v_stokes_swell(jc,jb) + ci(jc)
          u_stokes_sea(jc,jb)   = u_stokes_sea(jc,jb) + si1(jc)
          v_stokes_sea(jc,jb)   = v_stokes_sea(jc,jb) + ci1(jc)
        END DO

      END DO freqs

      ! Addition of HF tail following Breivik (2016)
      DO jc = i_startidx, i_endidx
        si1(jc)  = 0._wp
        ci1(jc)  = 0._wp
      END DO

      DO jd = 1, wc%ndirs
        DO jc = i_startidx, i_endidx
          si1(jc) = si1(jc) + wesd(wc%nfreqs)%ptr(jc,jd,jb) * wc%sin_dir(jd)
          ci1(jc) = ci1(jc) + wesd(wc%nfreqs)%ptr(jc,jd,jb) * wc%cos_dir(jd)
        END DO
      END DO

      DO jc = i_startidx, i_endidx
        u_stokes_sea(jc,jb) = u_stokes_sea(jc,jb) + const_tail*si1(jc)
        v_stokes_sea(jc,jb) = v_stokes_sea(jc,jb) + const_tail*ci1(jc)
      END DO

    END DO
!$OMP ENDDO NOWAIT
!$OMP END PARALLEL

  END SUBROUTINE stokes_drift_split

  !>
  !! Calculation of Stokes drift profile from the full spectral integral
  !! Reference:
  !! Kern E. Kenyon, JGR, Vol 74 NO 28, 1969
  !! O. Breivik, J.-R. Bidlot & P. Janssen (2016) (high-frequency tail)
  !!
  SUBROUTINE stokes_profile_spectrum_split(p_patch, wave_config, wave_num_c, depth, last_idx_depth, wesd, mask, &
  &                                        u3d_stokes_swell, v3d_stokes_swell, u3d_stokes_sea, v3d_stokes_sea)

    CHARACTER(*), PARAMETER :: routine = modname//'::stokes_profile'

    TYPE(t_patch),               INTENT(IN)    :: p_patch
    TYPE(t_wave_config), TARGET, INTENT(IN)    :: wave_config
    REAL(wp),                    INTENT(IN)    :: wave_num_c(:,:,:)  !< wave number (1/m)
    REAL(wp),                    INTENT(IN)    :: depth(:,:)
    INTEGER,                     INTENT(IN)    :: last_idx_depth(:,:)
    TYPE(t_wesd),                INTENT(IN)    :: wesd(:)            !< energy spectral bins
    INTEGER,                     INTENT(IN)    :: mask(:,:,:,:)
    REAL(wp),                    INTENT(INOUT) :: u3d_stokes_swell(:,:,:)
    REAL(wp),                    INTENT(INOUT) :: v3d_stokes_swell(:,:,:)
    REAL(wp),                    INTENT(INOUT) :: u3d_stokes_sea(:,:,:)
    REAL(wp),                    INTENT(INOUT) :: v3d_stokes_sea(:,:,:)

    TYPE(t_wave_config), POINTER :: wc => NULL()

    REAL(wp) :: ak, akd, fact, akcz, const_tail
    REAL(wp) :: si(nproma), ci(nproma), si1(nproma), ci1(nproma), kc(nproma)
    INTEGER  :: i_rlstart, i_rlend, i_startblk, i_endblk
    INTEGER  :: i_startidx, i_endidx
    INTEGER  :: jc,jb,jf,jd,jk

    wc => wave_config

    const_tail = 2._wp*wc%DELTH*( pi2*wc%freqs(wc%nfreqs) )**4/(pi2*grav)

    i_rlstart  = 1
    i_rlend    = min_rlcell_int
    i_startblk = p_patch%cells%start_block(i_rlstart)
    i_endblk   = p_patch%cells%end_block(i_rlend)

!$OMP PARALLEL
    CALL init(u3d_stokes_swell, lacc=.FALSE.)
    CALL init(v3d_stokes_swell, lacc=.FALSE.)
    CALL init(u3d_stokes_sea,   lacc=.FALSE.)
    CALL init(v3d_stokes_sea,   lacc=.FALSE.)
!$OMP BARRIER
!$OMP DO PRIVATE(jb,jc,jf,jd,jk,i_startidx,i_endidx,ak,akd,si,ci,si1,ci1,fact,kc,akcz) ICON_OMP_DEFAULT_SCHEDULE
    DO jb = i_startblk, i_endblk
      CALL get_indices_c( p_patch, jb, i_startblk, i_endblk,      &
        &                 i_startidx, i_endidx, i_rlstart, i_rlend)

      DO jk = 1,wc%oce_stokes_nlev
        ! initialisation of si, ci
        DO jc = i_startidx, i_endidx
          si(jc) = 0._wp
          ci(jc) = 0._wp
          si1(jc) = 0._wp
          ci1(jc) = 0._wp
        END DO

        freqs:DO jf = 1,wc%nfreqs
          DO jd = 1, wc%ndirs
            DO jc = i_startidx, i_endidx
              IF(mask(jc,jd,jf,jb)==1) THEN !swell components
                si(jc) = si(jc) + wesd(jf)%ptr(jc,jd,jb) * wc%sin_dir(jd)
                ci(jc) = ci(jc) + wesd(jf)%ptr(jc,jd,jb) * wc%cos_dir(jd)
              ELSE
                si1(jc) = si1(jc) + wesd(jf)%ptr(jc,jd,jb) * wc%sin_dir(jd)
                ci1(jc) = ci1(jc) + wesd(jf)%ptr(jc,jd,jb) * wc%cos_dir(jd)
              END IF
            END DO
          END DO

          DO jc = i_startidx, i_endidx
            ak = wave_num_c(jc,jf,jb)
            akd = ak * MIN(depth(jc,jb),wc%stokes_depth)

            ! Stokes drift integrand factor as function of depth
            fact = 2._wp*grav*ak**2  * COSH(2._wp*akd - 2._wp*ak*MIN(wc%oce_stokes_mc(jk),wc%oce_stokes_mc(last_idx_depth(jc,jb)))) &
              &    / ( pi2*wc%freqs(jf) * SINH(2._wp*akd) ) * wc%DFIM(jf)

            si(jc) = fact * si(jc)
            ci(jc) = fact * ci(jc)
            si1(jc) = fact * si1(jc)
            ci1(jc) = fact * ci1(jc)

            u3d_stokes_swell(jc,jk,jb) = u3d_stokes_swell(jc,jk,jb) + si(jc)
            v3d_stokes_swell(jc,jk,jb) = v3d_stokes_swell(jc,jk,jb) + ci(jc)

            u3d_stokes_sea(jc,jk,jb) = u3d_stokes_sea(jc,jk,jb) + si1(jc)
            v3d_stokes_sea(jc,jk,jb) = v3d_stokes_sea(jc,jk,jb) + ci1(jc)
          END DO
        END DO freqs

      END DO


    !------------------------------------------------------------------------------------------------
    !! Calculate Stokes drift high-frequency tail as function of z: Philips spectrum assumed for f>fc
    ! Reference:
    ! O. Breivik, J.-R. Bidlot & P. Janssen, 2016
    !------------------------------------------------------------------------------------------------

      DO jc = i_startidx, i_endidx
        si1(jc) = 0._wp
        ci1(jc) = 0._wp
        kc(jc)  = wave_num_c(jc,wc%nfreqs,jb)
      END DO

      DO jd = 1, wc%ndirs
       DO jc = i_startidx, i_endidx
          si1(jc) = si1(jc) + wesd(wc%nfreqs)%ptr(jc,jd,jb) * wc%sin_dir(jd)
          ci1(jc) = ci1(jc) + wesd(wc%nfreqs)%ptr(jc,jd,jb) * wc%cos_dir(jd)
       END DO
      END DO

      DO jk = 1,MAXVAL(last_idx_depth(i_startidx:i_endidx,jb))
        DO jc = i_startidx, i_endidx
          IF (jk <= last_idx_depth(jc,jb)) THEN
            akcz = -kc(jc)*wc%oce_stokes_mc(jk)
            u3d_stokes_sea(jc,jk,jb) = u3d_stokes_sea(jc,jk,jb) + const_tail*si1(jc)*( EXP(2._wp*akcz) - SQRT(-pi2*akcz)*ERFC(SQRT(-2._wp*akcz)) )
            v3d_stokes_sea(jc,jk,jb) = v3d_stokes_sea(jc,jk,jb) + const_tail*ci1(jc)*( EXP(2._wp*akcz) - SQRT(-pi2*akcz)*ERFC(SQRT(-2._wp*akcz)) )
          END IF
        END DO
      END DO

    END DO
!$OMP ENDDO NOWAIT
!$OMP END PARALLEL

  END SUBROUTINE stokes_profile_spectrum_split



  !>
  !! Parametrisation of Stokes profile from Philips spectrum using surface value and Stokes transport
  !! Reference:
  !! O. Breivik, J.-R. Bidlot & P. Janssen (2016)
  !!
  SUBROUTINE stokes_profile_breivik_split(p_patch, wave_config, wave_num_c, last_idx_depth, wesd, mask,     &
  &                                       u_stokes_swell, v_stokes_swell, u_stokes_sea, v_stokes_sea,       &
  &                                       u3d_stokes_swell, v3d_stokes_swell, u3d_stokes_sea, v3d_stokes_sea)

    CHARACTER(*), PARAMETER :: routine = modname//'::stokes_profile'

    TYPE(t_patch),               INTENT(IN)    :: p_patch
    TYPE(t_wave_config), TARGET, INTENT(IN)    :: wave_config
    REAL(wp),                    INTENT(IN)    :: wave_num_c(:,:,:)  !< wave number (1/m)
    INTEGER,                     INTENT(IN)    :: last_idx_depth(:,:)
    TYPE(t_wesd),                INTENT(IN)    :: wesd(:)            !< energy spectral bins
    INTEGER,                     INTENT(IN)    :: mask(:,:,:,:)
    REAL(wp),                    INTENT(IN)    :: u_stokes_swell(:,:)
    REAL(wp),                    INTENT(IN)    :: v_stokes_swell(:,:)
    REAL(wp),                    INTENT(IN)    :: u_stokes_sea(:,:)
    REAL(wp),                    INTENT(IN)    :: v_stokes_sea(:,:)
    REAL(wp),                    INTENT(INOUT) :: u3d_stokes_swell(:,:,:)
    REAL(wp),                    INTENT(INOUT) :: v3d_stokes_swell(:,:,:)
    REAL(wp),                    INTENT(INOUT) :: u3d_stokes_sea(:,:,:)
    REAL(wp),                    INTENT(INOUT) :: v3d_stokes_sea(:,:,:)

    TYPE(t_wave_config), POINTER :: wc => NULL()

    REAL(wp) :: ak, akbz, akbz1, akcz, const_tail
    REAL(wp) :: temp0(nproma), temp1(nproma)
    REAL(wp) :: si(nproma), ci(nproma), kc(nproma), ust(nproma), vst(nproma)
    REAL(wp) :: Tstokes0(nproma), Tstokes1(nproma), kbar0(nproma), kbar1(nproma)

    INTEGER  :: i_rlstart, i_rlend, i_startblk, i_endblk
    INTEGER  :: i_startidx, i_endidx
    INTEGER  :: jc,jb,jf,jd,jk

    i_rlstart  = 1
    i_rlend    = min_rlcell_int
    i_startblk = p_patch%cells%start_block(i_rlstart)
    i_endblk   = p_patch%cells%end_block(i_rlend)

    wc => wave_config

    const_tail = 2._wp*wc%DELTH*( pi2*wc%freqs(wc%nfreqs) )**4/(pi2*grav)


!$OMP PARALLEL
    CALL init(u3d_stokes_swell, lacc=.FALSE.)
    CALL init(v3d_stokes_swell, lacc=.FALSE.)
    CALL init(u3d_stokes_sea,   lacc=.FALSE.)
    CALL init(v3d_stokes_sea,   lacc=.FALSE.)
!$OMP DO PRIVATE(jb,jc,jf,jd,jk,i_startidx,i_endidx,ak,akbz,akbz1,akcz,si,ci,   &
!$OMP            kc,ust,vst,temp0,temp1,Tstokes0,Tstokes1,kbar0,kbar1) ICON_OMP_DEFAULT_SCHEDULE
    DO jb = i_startblk, i_endblk
      CALL get_indices_c( p_patch, jb, i_startblk, i_endblk,      &
        &                 i_startidx, i_endidx, i_rlstart, i_rlend)

      !---------------------------------------------------------------------------------------------
      ! Subtraction of HF tail from surface Stokes drift to calculate vertical profile

      DO jc = i_startidx, i_endidx
          si(jc) = 0._wp
          ci(jc) = 0._wp
          kc(jc) = wave_num_c(jc,wc%nfreqs,jb)
          Tstokes0(jc) = 0._wp
          Tstokes1(jc) = 0._wp
          kbar0(jc)    = 0._wp
          kbar1(jc)    = 0._wp
      END DO

      DO jd = 1, wc%ndirs
        DO jc = i_startidx, i_endidx
           si(jc) = si(jc) + const_tail*wesd(wc%nfreqs)%ptr(jc,jd,jb) * wc%sin_dir(jd)
           ci(jc) = ci(jc) + const_tail*wesd(wc%nfreqs)%ptr(jc,jd,jb) * wc%cos_dir(jd)
        END DO
      END DO

      DO jc = i_startidx, i_endidx
        ust(jc) = u_stokes_sea(jc,jb) - si(jc)
        vst(jc) = v_stokes_sea(jc,jb) - ci(jc)
      END DO

      !---------------------------------------------------------------------------------------------


      DO jf = 1,wc%nfreqs
        DO jc = i_startidx, i_endidx
          temp0(jc) = 0._wp
          temp1(jc) = 0._wp
        END DO

        DO jd = 1, wc%ndirs
          DO jc = i_startidx, i_endidx
            IF (mask(jc,jd,jf,jb)==1) THEN  !swell
                temp0(jc) = temp0(jc) + wesd(jf)%ptr(jc,jd,jb)
            ELSE                            !windsea
                temp1(jc) = temp1(jc) + wesd(jf)%ptr(jc,jd,jb)
            END IF
          END DO
        END DO

        DO jc = i_startidx, i_endidx
          ak = wave_num_c(jc,jf,jb)
          Tstokes0(jc) = Tstokes0(jc)+temp0(jc)*grav*ak/(pi2*wc%freqs(jf))*wc%DFIM(jf)
          Tstokes1(jc) = Tstokes1(jc)+temp1(jc)*grav*ak/(pi2*wc%freqs(jf))*wc%DFIM(jf)
        END DO
      END DO !jf

      DO jc = i_startidx, i_endidx
        kbar0(jc) = SQRT(u_stokes_swell(jc,jb)**2+v_stokes_swell(jc,jb)**2)/MAX(6._wp*Tstokes0(jc),EPS1)
        kbar1(jc) = SQRT(ust(jc)**2+vst(jc)**2)/MAX(6._wp*Tstokes1(jc),EPS1)
      END DO

      DO jk = 1,MAXVAL(last_idx_depth(i_startidx:i_endidx,jb))
        DO jc = i_startidx, i_endidx
          IF (jk <= last_idx_depth(jc,jb)) THEN
            akbz  = -kbar0(jc)*wc%oce_stokes_mc(jk)
            akbz1 = -kbar1(jc)*wc%oce_stokes_mc(jk)
            u3d_stokes_swell(jc,jk,jb) = u_stokes_swell(jc,jb)*( EXP(2._wp*akbz) - SQRT(-pi2*akbz)*ERFC(SQRT(-2._wp*akbz)) )
            v3d_stokes_swell(jc,jk,jb) = v_stokes_swell(jc,jb)*( EXP(2._wp*akbz) - SQRT(-pi2*akbz)*ERFC(SQRT(-2._wp*akbz)) )
            u3d_stokes_sea(jc,jk,jb)   = ust(jc)*( EXP(2._wp*akbz1) - SQRT(-pi2*akbz1)*ERFC(SQRT(-2._wp*akbz1)) )
            v3d_stokes_sea(jc,jk,jb)   = vst(jc)*( EXP(2._wp*akbz1) - SQRT(-pi2*akbz1)*ERFC(SQRT(-2._wp*akbz1)) )
          END IF
        END DO
      END DO

      !------------------------------------------------------------------------------------------------
      ! Calculate Stokes drift high-frequency tail as function of z: Philips spectrum assumed for f>fc
      ! Reference: O. Breivik, J.-R. Bidlot & P. Janssen, 2016
      !------------------------------------------------------------------------------------------------

      DO jk = 1,MAXVAL(last_idx_depth(i_startidx:i_endidx,jb))
        DO jc = i_startidx, i_endidx
          IF (jk <= last_idx_depth(jc,jb)) THEN
            akcz = -kc(jc)*wc%oce_stokes_mc(jk)
            u3d_stokes_sea(jc,jk,jb) = u3d_stokes_sea(jc,jk,jb) + si(jc)*( EXP(2._wp*akcz) - SQRT(-pi2*akcz)*ERFC(SQRT(-2._wp*akcz)) )
            v3d_stokes_sea(jc,jk,jb) = v3d_stokes_sea(jc,jk,jb) + ci(jc)*( EXP(2._wp*akcz) - SQRT(-pi2*akcz)*ERFC(SQRT(-2._wp*akcz)) )
          END IF
        END DO
      END DO

    END DO
!$OMP ENDDO NOWAIT
!$OMP END PARALLEL


  END SUBROUTINE stokes_profile_breivik_split

END MODULE mo_wave_stokes_split
