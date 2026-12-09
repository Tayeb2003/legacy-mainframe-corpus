! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Refraction of spectral surface wave energy
!
! Literature: The WAM model - A third Generation Ocean Wave Prediction Model, 1988

!----------------------------
#include "omp_definitions.inc"
!----------------------------
MODULE mo_wave_refraction

  USE mo_kind,                ONLY: wp
  USE mo_impl_constants,      ONLY: MAX_CHAR_LENGTH, min_rlcell_int
  USE mo_model_domain,        ONLY: t_patch
  USE mo_wave_types,          ONLY: t_wesd
  USE mo_wave_config,         ONLY: t_wave_config
  USE mo_grid_config,         ONLY: grid_sphere_radius
  USE mo_parallel_config,     ONLY: nproma
  USE mo_math_constants,      ONLY: pi, pi2
  USE mo_loopindices,         ONLY: get_indices_c

  IMPLICIT NONE

  PRIVATE

  !> module name string
  CHARACTER(LEN=*), PARAMETER :: modname = 'mo_wave_refraction'

  PUBLIC :: wave_refraction

CONTAINS

  !>
  !! Calculate grid, depth and current refraction
  !!
  !! Based on WAM shallow water with depth and current refraction
  !! P_SPHER_SHALLOW_CURR
  !!
  SUBROUTINE wave_refraction(p_patch, wave_config, dtime, wave_num_c, gv_c, depth, &
    &                        depth_grad, wesd_now, wesd_new)

    CHARACTER(len=MAX_CHAR_LENGTH), PARAMETER :: &
         routine = modname//':wave_refraction'

    TYPE(t_patch),               INTENT(IN)   :: p_patch
    TYPE(t_wave_config), TARGET, INTENT(IN)   :: wave_config
    REAL(wp),                    INTENT(IN)   :: dtime                ! integration time step [s]
    REAL(wp),                    INTENT(IN)   :: wave_num_c(:,:,:)
    REAL(wp),                    INTENT(IN)   :: gv_c(:,:,:)          ! group velocity at cell centers
    REAL(wp),                    INTENT(IN)   :: depth(:,:)
    REAL(wp),                    INTENT(IN)   :: depth_grad(:,:,:)    ! bathymetry gradient (2,nproma,nblks_c)
    TYPE(t_wesd),                INTENT(IN)   :: wesd_now(:)          ! energy before transport
    TYPE(t_wesd),                INTENT(INOUT):: wesd_new(:)          ! dim: wesd(nfreqs)%(nproma,ndirs,nblks_c)

    TYPE(t_wave_config), POINTER :: wc => NULL()

    INTEGER :: i_rlstart, i_rlend, i_startblk, i_endblk
    INTEGER :: i_startidx, i_endidx
    INTEGER :: jc, jb, jf, jd, isub
    INTEGER :: jdm1, jdp1                           ! index of direction -1/+1

    REAL(wp) :: DELTHR, DELTH, DELTR, DELTH0
    REAL(wp) :: akd, DTP, DTM, dDTC, dtime_sub
    REAL(wp) :: depth_proj                          ! bathymetric gradient projected onto the propagation direction
                                                    ! at the directional face
    REAL(wp) :: grid_ref                            ! grid-refraction factor
    REAL(wp) :: thdd(nproma,wave_config%ndirs)      ! depth-refraction contribution
    REAL(wp) :: delta_ref(nproma,wave_config%ndirs) ! increment due to directional refraction during one substep
    REAL(wp) :: tsihkd(nproma)                      ! frequency-dependent shallow-water coefficient
    REAL(wp) :: tan_lat(nproma)
    REAL(wp) :: sin_dir_fwd(wave_config%ndirs), sin_dir_bwd
    REAL(wp) :: cos_dir_fwd(wave_config%ndirs)
    REAL(wp) :: sm(wave_config%ndirs), sp(wave_config%ndirs)  ! geometric factors for grid-refraction flux
                                                              ! through backward/forward theta-faces
    REAL(wp), TARGET  :: wesd_tmp(nproma,wave_config%ndirs)
    REAL(wp), POINTER, CONTIGUOUS :: wesd_ptr(:,:)

    wc => wave_config

    dtime_sub = dtime/REAL(wc%nsubs_refrac,wp) ! substepping time step

    DELTH  = 2.0_wp*pi/REAL(wc%ndirs,wp)
    DELTR  = DELTH * grid_sphere_radius
    DELTH0 = 0.5_wp * dtime_sub / DELTR
    DELTHR = 0.5_wp * dtime_sub / DELTH

    ! geometric calculations for transport in theta-coordinates
    !
    DO jd = 1,wc%ndirs
      jdm1 = wc%dir_neig_ind(1,jd)  !index of direction - 1
      jdp1 = wc%dir_neig_ind(2,jd)  !index of direction + 1

      sin_dir_fwd(jd) = wc%sin_dir(jd) + wc%sin_dir(jdp1)
      sin_dir_bwd     = wc%sin_dir(jd) + wc%sin_dir(jdm1)
      cos_dir_fwd(jd) = wc%cos_dir(jd) + wc%cos_dir(jdp1)

      sm(jd) = DELTH0 * sin_dir_bwd
      sp(jd) = DELTH0 * sin_dir_fwd(jd)
    ENDDO

    i_rlstart  = 1
    i_rlend    = min_rlcell_int
    i_startblk = p_patch%cells%start_block(i_rlstart)
    i_endblk   = p_patch%cells%end_block(i_rlend)

!$OMP PARALLEL
!$OMP DO PRIVATE(jb,jf,jd,jc,i_startidx,i_endidx,isub,depth_proj,akd,tsihkd,grid_ref,thdd,wesd_ptr, &
!$OMP            wesd_tmp,jdm1,jdp1,dtp,dtm,dDTC,delta_ref,tan_lat) ICON_OMP_DEFAULT_SCHEDULE
    DO jb = i_startblk, i_endblk
      CALL get_indices_c( p_patch, jb, i_startblk, i_endblk,           &
           &                 i_startidx, i_endidx, i_rlstart, i_rlend)

      DO jc = i_startidx, i_endidx
        tan_lat(jc) = TAN(p_patch%cells%center(jc,jb)%lat)
      ENDDO

      DO jf = 1,wc%nfreqs

        DO jc = i_startidx, i_endidx
          akd = wave_num_c(jc,jf,jb) * depth(jc,jb)
          IF (akd <= 10.0_wp) THEN
            tsihkd(jc) = (pi2 * wc%freqs(jf))/SINH(2.0_wp*akd)
          ELSE
            tsihkd(jc) = 0.0_wp
          END IF
        ENDDO

        ! depth refraction
        DO jd = 1,wc%ndirs
          DO jc = i_startidx, i_endidx
            depth_proj = sin_dir_fwd(jd) * depth_grad(2,jc,jb) &
                       - cos_dir_fwd(jd) * depth_grad(1,jc,jb)

            ! depth part of theta dot (multiplied by 0.5 delta_t/delta_theta)
            thdd(jc,jd) = DELTHR * depth_proj * tsihkd(jc)
          END DO !jc
        END DO !jd

        ! substepping
        DO isub = 1,wc%nsubs_refrac

          IF (isub == 1) THEN
            wesd_ptr => wesd_now(jf)%ptr(:,:,jb)
          ELSE
            wesd_ptr => wesd_tmp(:,:)
          ENDIF

          ! compute increment delta_F due to transport in theta space
          DO jd = 1,wc%ndirs

            jdm1 = wc%dir_neig_ind(1,jd)  !index of direction - 1
            jdp1 = wc%dir_neig_ind(2,jd)  !index of direction + 1

            DO jc = i_startidx, i_endidx

              ! grid refraction
              grid_ref = tan_lat(jc) * gv_c(jc,jf,jb)

              DTM = grid_ref * SM(jd) + thdd(jc,jdm1)
              DTP = grid_ref * SP(jd) + thdd(jc,jd)

              dDTC = -MAX(0._wp , DTP) + MIN(0._wp , DTM)
              DTP  = -MIN(0._wp , DTP)
              DTM  =  MAX(0._wp , DTM)

              delta_ref(jc,jd) = dDTC*wesd_ptr(jc,jd) + DTM*wesd_ptr(jc,jdm1) + DTP*wesd_ptr(jc,jdp1)
            END DO !jc
          END DO !jd

          IF (isub < wc%nsubs_refrac) THEN
            DO jd = 1,wc%ndirs
              DO jc = i_startidx, i_endidx
                wesd_tmp(jc,jd) = wesd_ptr(jc,jd) + delta_ref(jc,jd)
              END DO !jc
            END DO !jd
          ELSE
            DO jd = 1,wc%ndirs
              DO jc = i_startidx, i_endidx
                ! the last term in brackets is the total increment delta_ref,
                ! however, with the increment for the last substep nsubs_refrac excluded!
                wesd_new(jf)%ptr(jc,jd,jb) = wesd_new(jf)%ptr(jc,jd,jb) + delta_ref(jc,jd) &
                  &                        + (wesd_ptr(jc,jd) - wesd_now(jf)%ptr(jc,jd,jb))
              ENDDO
            ENDDO
          ENDIF

        ENDDO ! isub
      END DO !jf

    END DO !jb
!$OMP ENDDO NOWAIT
!$OMP END PARALLEL
  END SUBROUTINE wave_refraction

END MODULE mo_wave_refraction
