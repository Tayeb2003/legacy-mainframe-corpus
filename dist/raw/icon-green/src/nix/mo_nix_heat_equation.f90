! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!> Swiss snow cover scheme NIX (i.e. latin for snow)
!  Module: solving heat equation for snow

! ------------------------------------------------------------------------------
! Begin of module mo_nix_heat_equation
! ------------------------------------------------------------------------------

MODULE mo_nix_heat_equation

  USE mo_kind,                    ONLY: wp

  USE sfc_terra_data,             ONLY: eps_div, &
                                        ctalb

  USE mo_physical_constants,      ONLY: t0_melt  => tmelt , & ! absolute zero for temperature
                                        stbo              , & ! Stefan Boltzman constant
                                        clw                   ! specific heat of liquid water

  USE mo_nix_types,               ONLY: t_nix_t

  USE mo_nix_config,              ONLY: ldebug_nix

  USE mo_nix_snow_util,           ONLY: calc_rho          , &
                                        calc_hcap         , &
                                        calc_hcon

! ------------------------------------------------------------------------------
! DECLARATIONS
! ------------------------------------------------------------------------------

IMPLICIT NONE

PRIVATE

!------------------------------------------------------------------------------
! Anything public?
!------------------------------------------------------------------------------

PUBLIC :: heat_equation_implicit

CONTAINS

! =============================================================================
! + Begin subroutine: heat_equation_implicit
! ============================================================================

   SUBROUTINE heat_equation_implicit(nvec, ivstart, ivend, ke_snow, nix_state_t, &
       &                             run_mask, lw_dn_t, zrain_rate, soil_flux, &
       &                             t_so, t, dt, lacc, acc_async_queue)

      ! Subroutine arguments
      INTEGER, INTENT(IN)                          :: &
        nvec               , & ! < array dimensions
        ivstart            , & ! < start index for computations in the parallel program
        ivend                  ! < end index for computations in the parallel program

      INTEGER, INTENT(IN)                          :: &
        ke_snow                ! < number of snow layers

      TYPE(t_nix_t), INTENT(INOUT) :: &
        nix_state_t            ! NIX fields

    LOGICAL, DIMENSION(nvec), INTENT(IN) :: &
        run_mask                ! < Mask whether or not to run

      REAL (KIND=wp), DIMENSION(nvec), INTENT(IN) :: &
        lw_dn_t            , & ! downward longwave radiation         [W/m2]
        zrain_rate         , & ! rain rate                           [kg/(m^2 s)]
        soil_flux          , & ! soil flux (positive = upward)       [W/m2]
        t_so                   ! uppermost soil layer temperature    [K]

      REAL (KIND=wp), DIMENSION(nvec), INTENT(IN) :: &
        t                      ! "potential" air temperature (note: reduced to surface level) [K]

      REAL (KIND=wp), INTENT(IN)  ::  &
        dt                     ! time step

      LOGICAL, INTENT(IN) :: lacc            ! OpenACC flag
      INTEGER, INTENT(IN) :: acc_async_queue ! OpenACC queue number


      ! Local variables
      INTEGER :: ksn, i

      REAL (KIND=wp), DIMENSION(nvec, 1:ke_snow+1) :: &
         b_matrix                           , &       ! diagonal
         d_matrix                           , &       ! right hand side
         U                                  , &
         dU                                 , &
         ddU

      REAL (KIND=wp), DIMENSION(nvec, 2:ke_snow+1) :: &
         a_matrix                                     ! lower-diagonal (sub-diagonal)

      REAL (KIND=wp), DIMENSION(nvec, 1:ke_snow) :: &
         c_matrix                                     ! upper-diagonal (super-diagonal)

       REAL (KIND=wp) ::     &
         cc1, cc2          , &
         sum_sw_abs        , &
         emiss             , &
         t_emiss           , &
         coeff             , &
         delta_rad         , &
         gamma_r           , &
         c                 , &
         k                 , &
         maxddU            , &
         alpha_shf         , &
         gamma_soil

       REAL (KIND=wp), PARAMETER :: e_snow = (1._wp - ctalb) ! snow emissivity
       REAL (KIND=wp), PARAMETER :: tol = 0.0001_wp          ! Solver tolerance for convergence in heat equation solver

       LOGICAL, PARAMETER        :: verify_eb = .FALSE.      ! For debugging: verify if the solver maintains energy balance (note: only possible using explicit boundary conditions)
       LOGICAL, PARAMETER        :: force_explicit = .FALSE. ! If .TRUE.: always use explicit boundary conditions. If .FALSE.: only use explicit when the surface is wet
       REAL (KIND=wp), PARAMETER :: min_theta_expl = 0.01    ! Minimum liquid water content in surface layer to warrant explicit treatment of the upper boundary condition
       INTEGER, PARAMETER        :: maxiter = 200            ! Maximum number of iterations in heat equation solver
       INTEGER                   :: iteration
       LOGICAL                   :: crazy


    ! ------------------------------------------------------------------------------
    ! + Solve 1D heat equation - Implicit
    ! ------------------------------------------------------------------------------
    !$ACC DATA PRESENT(ivend) &
    !$ACC   CREATE(a_matrix(:,2:ke_snow+1), b_matrix(:,1:ke_snow+1), c_matrix(:,1:ke_snow), d_matrix(:,1:ke_snow+1)) &
    !$ACC   CREATE(U(:,1:ke_snow+1), dU(:,1:ke_snow+1), ddU(:,1:ke_snow+1)) ASYNC(acc_async_queue) IF(lacc)
    !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(acc_async_queue) IF(lacc)
    !$ACC LOOP GANG VECTOR PRIVATE(cc1, cc2, sum_sw_abs, maxddU, crazy) &
    !$ACC   PRIVATE(emiss, t_emiss, coeff, delta_rad, gamma_r, c, k, alpha_shf, gamma_soil)
    DO i = ivstart, ivend

      IF (nix_state_t%top_sn_t(i) .GE. 1 .AND. run_mask(i)) THEN  ! snow on the ground

        maxddU = 0.0_wp
        U(i,1:ke_snow+1) = 0.0_wp
        !$ACC LOOP SEQ
        DO ksn = 1, nix_state_t%top_sn_t(i) + 1
          U(i,ksn) = nix_state_t%t_sn_n_t(i,ksn)
        ENDDO
        dU(i,1:ke_snow+1) = 0.0_wp

        ! Preparations
        ! ------------

        ! Longwave emissivity and corresponding temperature
        emiss     = lw_dn_t(i)/(e_snow*stbo*t(i)*t(i)*t(i)*t(i))
        t_emiss   = sqrt(sqrt(emiss)) * t(i)

        ! Linearize exchange coefficient for sensible heat flux
        alpha_shf = nix_state_t%shflx_sn_t(i) / MERGE((t(i) - nix_state_t%t_sn_sfc_t(i)), &
                                                      eps_div, &
                                                      ABS(t(i) - nix_state_t%t_sn_sfc_t(i)) > eps_div)

        ! Linearize exchange coefficient for soil heat flux
        gamma_soil = soil_flux(i) / MERGE((t_so(i) - nix_state_t%t_sn_n_t(i,1)), &
                                          eps_div, &
                                          ABS(t_so(i) - nix_state_t%t_sn_n_t(i,1)) > eps_div)

        ! Exchange coefficient for rain energy
        gamma_r    = zrain_rate(i) * clw

        !$ACC LOOP SEQ
        iterloop: DO iteration = 1,maxiter

          ! ---------------------------
          ! + Preparations
          ! ---------------------------

          a_matrix(i,2:ke_snow+1) = 0.0_wp
          b_matrix(i,1:ke_snow+1) = 0.0_wp
          c_matrix(i,1:ke_snow) = 0.0_wp
          d_matrix(i,1:ke_snow+1) = 0.0_wp
          ddU(i,1:ke_snow+1) = dU(i,1:ke_snow+1)
          dU(i,1:ke_snow+1) = 0.0_wp

          ! Net longwave radiation coefficient: non-linear dependence on snow surface temperature
          delta_rad = e_snow * stbo * (U(i,nix_state_t%top_sn_t(i)+1) * U(i,nix_state_t%top_sn_t(i)+1) + t_emiss * t_emiss) &
                                    * (U(i,nix_state_t%top_sn_t(i)+1) + t_emiss)

          ! Set up the solver for the tridiagonal form:
          !$ACC LOOP SEQ
          DO ksn = 1, nix_state_t%top_sn_t(i)
            c = (nix_state_t%dzm_sn_t(i,ksn) * calc_rho(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn))    &
                                             * calc_hcap(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)))  &
                                             / ( 6.0_wp * dt )
            k = calc_hcon(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)) / nix_state_t%dzm_sn_t(i,ksn)

            ! SNOWPACK: Se[0][0] = Se[1][1] = k;
            b_matrix(i,ksn)   = b_matrix(i,ksn)   + k
            b_matrix(i,ksn+1) = b_matrix(i,ksn+1) + k

            ! SNOWPACK: Se[0][1] = Se[1][0] = -k;
            a_matrix(i,ksn+1) = a_matrix(i,ksn+1) - k
            c_matrix(i,ksn)   = c_matrix(i,ksn)   - k

            ! SNOWPACK: Add the implicit time integration term to the right hand side
            d_matrix(i,ksn)   = d_matrix(i,ksn)   - (k * nix_state_t%t_sn_n_t(i,ksn)   - k * nix_state_t%t_sn_n_t(i,ksn+1))
            d_matrix(i,ksn+1) = d_matrix(i,ksn+1) - (k * nix_state_t%t_sn_n_t(i,ksn+1) - k * nix_state_t%t_sn_n_t(i,ksn)  )

            ! SNOWPACK: Now add the heat capacitity matrix
            b_matrix(i,ksn)   = b_matrix(i,ksn)   + 2.0_wp * c
            b_matrix(i,ksn+1) = b_matrix(i,ksn+1) + 2.0_wp * c

            a_matrix(i,ksn+1) = a_matrix(i,ksn+1) + c
            c_matrix(i,ksn)   = c_matrix(i,ksn)   + c

            ! SNOWPACK: Heat the element via short-wave radiation
            d_matrix(i,ksn+1) = d_matrix(i,ksn+1) + nix_state_t%swflx_sn_abs_t(i,ksn)

            ! Add upper boundary conditions (the surface energy balance)
            IF (ksn .EQ. nix_state_t%top_sn_t(i)) THEN
              IF(nix_state_t%theta_w_sn_t(i,ksn) .GT. min_theta_expl .OR. force_explicit) THEN
                ! Explicit
                d_matrix(i,ksn+1) = d_matrix(i,ksn+1)                                              &
                  & + (lw_dn_t(i) - e_snow*stbo*(nix_state_t%t_sn_n_t(i,ksn+1)**4))                & ! Net longwave radiation
                  & + nix_state_t%lhflx_sn_t(i)                                                    & ! Latent heat flux
                  & + nix_state_t%shflx_sn_t(i)                                                    & ! Sensible heat flux
                  & + gamma_r * (t(i) - nix_state_t%t_sn_n_t(i,ksn+1))                               ! Rain energy
               ELSE
                ! Implicit
                d_matrix(i,ksn+1) = d_matrix(i,ksn+1) + nix_state_t%lhflx_sn_t(i)
                IF (ABS(t(i) - nix_state_t%t_sn_sfc_t(i)) > eps_div) THEN
                  d_matrix(i,ksn+1) = d_matrix(i,ksn+1) + alpha_shf * t(i)                           ! Sensible heat flux linearization
                  d_matrix(i,ksn+1) = d_matrix(i,ksn+1) - alpha_shf * nix_state_t%t_sn_n_t(i,ksn+1)
                  b_matrix(i,ksn+1) = b_matrix(i,ksn+1) + alpha_shf
                ELSE
                  d_matrix(i,ksn+1) = d_matrix(i,ksn+1) + nix_state_t%shflx_sn_t(i)                  ! Sensible heat flux linearization not possible due to too small temperature difference
                ENDIF
                d_matrix(i,ksn+1) = d_matrix(i,ksn+1) + delta_rad * t_emiss                          ! Longwave radiation linearization
                d_matrix(i,ksn+1) = d_matrix(i,ksn+1) + gamma_r * t(i)                               ! Rain energy linearization
                b_matrix(i,ksn+1) = b_matrix(i,ksn+1) + (delta_rad + gamma_r)
                d_matrix(i,ksn+1) = d_matrix(i,ksn+1) - (delta_rad + gamma_r) * nix_state_t%t_sn_n_t(i,ksn+1)
               ENDIF
            ENDIF

            ! Add lower boundary condition
            IF (ksn .EQ. 1) THEN
              ! For Dirichlet, use the line below:
              !b_matrix(i,ksn) = 1E12_wp
              ! For Neumann with soil heat flux, use the line below:
              IF(nix_state_t%theta_w_sn_t(i,ksn) .GT. min_theta_expl    &
                 .OR. ABS(t_so(i) - nix_state_t%t_sn_n_t(i,1)) < eps_div  &
                 .OR. force_explicit) THEN
                ! Explicit
                d_matrix(i,ksn) = d_matrix(i,ksn) + soil_flux(i)
              ELSE
                ! Implicit, FIXNIX: check implementation
                d_matrix(i,ksn) = d_matrix(i,ksn) + gamma_soil * t_so(i)                             ! Soil heat flux linearization
                d_matrix(i,ksn) = d_matrix(i,ksn) - gamma_soil * nix_state_t%t_sn_n_t(i,1)
                b_matrix(i,ksn) = b_matrix(i,ksn) + gamma_soil
              ENDIF
            ENDIF

          ENDDO !ksn


          ! ------------------------------------------------------------
          ! Solve the system - Thomas Algorithm
          ! ------------------------------------------------------------

          ! Step 1: forward elimination
          !$ACC LOOP SEQ
          DO ksn=2,nix_state_t%top_sn_t(i)+1
            coeff  = a_matrix(i,ksn)/b_matrix(i,ksn-1)
            b_matrix(i,ksn) = b_matrix(i,ksn) - coeff * c_matrix(i,ksn-1)
            d_matrix(i,ksn) = d_matrix(i,ksn) - coeff * d_matrix(i,ksn-1)
#ifndef _OPENACC
            IF (ldebug_nix .AND. ABS(b_matrix(i,ksn)) .LT. 1E-12_wp) THEN
              WRITE(*,*) "NIX WARNING: THOMAS ALGORITHM UNSTABLE"
            ENDIF
#endif
          ENDDO

          dU(i,1:ke_snow+1) = 0.0_wp

          ! Step 2: back substitution
          dU(i,nix_state_t%top_sn_t(i)+1) = d_matrix(i,nix_state_t%top_sn_t(i)+1)/b_matrix(i,nix_state_t%top_sn_t(i)+1)

          !$ACC LOOP SEQ
          DO ksn=nix_state_t%top_sn_t(i),1,-1
            dU(i,ksn) = (d_matrix(i,ksn) - c_matrix(i,ksn) * dU(i,ksn+1))/b_matrix(i,ksn)
          ENDDO

          !$ACC LOOP SEQ
          DO ksn = 1,nix_state_t%top_sn_t(i)+1
            ddU(i,ksn) = dU(i,ksn) - ddU(i,ksn)
            IF (maxddU .LT. abs(ddU(i,ksn)) .OR. ksn .EQ. 1) THEN
              maxddU = abs(ddU(i,ksn))
            ENDIF
            U(i,ksn) = U(i,ksn) + ddU(i,ksn)
          ENDDO

          IF (maxddU < tol) THEN
            EXIT iterloop
          ENDIF

        ENDDO iterloop ! iteration

        crazy = .FALSE.
        !$ACC LOOP SEQ
        DO ksn=1,nix_state_t%top_sn_t(i)+1
          IF (U(i,ksn) .LT. 100._wp .OR. U(i,ksn) .GT. 400) THEN
            crazy = .TRUE.
          ENDIF
        ENDDO

#ifndef _OPENACC
        IF (ldebug_nix .AND. (iteration .GE. maxiter .OR. crazy)) THEN
          WRITE(*,*) "NIX WARNING: Temperature equation did not converge in ", iteration, " iterations for ", nix_state_t%top_sn_t(i), "layers at i=", i
          !$ACC LOOP SEQ
          DO ksn=1,nix_state_t%top_sn_t(i)+1
            WRITE(*,*) "  ", ksn, nix_state_t%t_sn_n_t(i,ksn), U(i,ksn)
          ENDDO
          !$ACC LOOP SEQ
          DO ksn=1,nix_state_t%top_sn_t(i)
            WRITE(*,*) "  SWABS: ", ksn, nix_state_t%swflx_sn_abs_t(i,ksn)
            WRITE(*,*) "  VOL I / W: ", ksn, nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)
            WRITE(*,*) "  DZM / AGE: ", ksn, nix_state_t%dzm_sn_t(i,ksn), nix_state_t%age_sn_t(i,ksn)
          ENDDO
          WRITE(*,*) "  SFC_T: ", (nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1)), nix_state_t%t_sn_sfc_t(i)
          WRITE(*,*) "  LHF: ", nix_state_t%lhflx_sn_t(i), " SHF: ", nix_state_t%shflx_sn_t(i)
          WRITE(*,*) "  LWin: ", lw_dn_t(i), " LWout: ", e_snow*stbo*(nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1)**4)
          WRITE(*,*) "  Rain: ", gamma_r * (t(i) - nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1)), " T: ", t(i)
          WRITE(*,*) "  Soil: ", soil_flux(i), t_so(i)
        ENDIF
#endif

        ! Update nodal temperature
        !$ACC LOOP SEQ
        DO ksn=1,nix_state_t%top_sn_t(i)+1
          nix_state_t%t_sn_n_t(i,ksn) = U(i,ksn)
        ENDDO

#ifndef _OPENACC
        IF (verify_eb) THEN
          ! Calculate initial cold content [J m**-2]
          cc1 = 0._wp
          cc2 = 0._wp
          sum_sw_abs = 0._wp
          !$ACC LOOP SEQ
          DO ksn = 1, nix_state_t%top_sn_t(i)
            ! Inital cold content
            cc1 = cc1 + (nix_state_t%t_sn_t(i,ksn) - t0_melt) * &
                         calc_hcap(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)) * &
                         calc_rho(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)) * &
                         nix_state_t%dzm_sn_t(i,ksn)

            ! Sum of absorbed shortwave radiation
            sum_sw_abs = sum_sw_abs + nix_state_t%swflx_sn_abs_t(i,ksn) * nix_state_t%dzm_sn_t(i,ksn)

            ! Update layer temperatures with new solution
            nix_state_t%t_sn_t(i,ksn) = 0.5_wp * (nix_state_t%t_sn_n_t(i,ksn) + nix_state_t%t_sn_n_t(i,ksn+1))

            ! End cold content
            cc2 = cc2 + (nix_state_t%t_sn_t(i,ksn) - t0_melt) * &
                         calc_hcap(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)) * &
                         calc_rho(nix_state_t%theta_i_sn_t(i,ksn), nix_state_t%theta_w_sn_t(i,ksn)) * &
                         nix_state_t%dzm_sn_t(i,ksn)
          ENDDO
          IF (nix_state_t%top_sn_t(i) .GE. ke_snow-1) THEN
            WRITE(*,*) "EB: ", (cc2-cc1), dt * ( sum_sw_abs                                            &
              & + (lw_dn_t(i) - e_snow*stbo*(nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1)**4)) & ! Net longwave radiation
              & + nix_state_t%lhflx_sn_t(i)                                                         & ! Latent heat flux
              & + nix_state_t%shflx_sn_t(i)                                                         & ! Sensible heat flux
              & + gamma_r * (t(i) - nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1))              & ! Rain energy
              & + soil_flux(i) )                                                                      ! Soil flux
          ENDIF
        ENDIF
#endif

        ! Update element temperature
        !$ACC LOOP SEQ
        DO ksn=1,nix_state_t%top_sn_t(i)
          nix_state_t%t_sn_t(i,ksn) = 0.5_wp * (nix_state_t%t_sn_n_t(i,ksn) + nix_state_t%t_sn_n_t(i,ksn+1))
        ENDDO

        ! Update surface temperature
        nix_state_t%t_sn_sfc_t(i) = MIN(nix_state_t%t_sn_n_t(i,nix_state_t%top_sn_t(i)+1), t0_melt)

      ENDIF !snow on the ground

    ENDDO !end of i
    !$ACC END PARALLEL
    !$ACC END DATA

! =============================================================================
! - END subroutine: heat_equation_implicit
! ============================================================================

  END SUBROUTINE heat_equation_implicit


!------------------------------------------------------------------------------
! End of module mo_nix_heat_equation
!------------------------------------------------------------------------------

END MODULE mo_nix_heat_equation
