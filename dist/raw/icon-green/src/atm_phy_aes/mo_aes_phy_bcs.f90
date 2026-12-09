! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Prepares boundary conditions needed for ECHAM physics

!----------------------------
#include "omp_definitions.inc"
!----------------------------

MODULE mo_aes_phy_bcs

  USE mo_kind                       ,ONLY: wp, dp
  USE mtime                         ,ONLY: datetime ,                        &
       &                                   timedelta, max_timedelta_str_len, &
       &                                   operator(+), operator(-), operator(*),          &
       &                                   operator(<=),operator(>),                       &
       &                                   getTotalSecondsTimeDelta,                       &
       &                                   isCurrentEventActive
  USE mo_util_mtime                 ,ONLY: mtime_timedelta_from_fseconds
  USE mo_model_domain               ,ONLY: t_patch
  USE mo_impl_constants             ,ONLY: max_dom

  USE mo_aes_phy_memory             ,ONLY: t_aes_phy_field, prm_field
  USE mo_aes_phy_config             ,ONLY: aes_phy_config, aes_phy_tc, dt_zero
  USE mo_aes_rad_config             ,ONLY: aes_rad_config
  USE mo_coupling_config            ,ONLY: is_coupled_to_aero, is_coupled_to_o3
  USE mo_ccycle_config              ,ONLY: ccycle_config
  USE mo_radiation_solar_data       ,ONLY: ssi_cmip6_picontrol
  USE mo_orbit                      ,ONLY: get_orbit_times, orbit_kepler, orbit_vsop87
  USE mo_solar_parameters           ,ONLY: solar_parameters
  USE mo_rte_rrtmgp_interface       ,ONLY: ssi_radt
  USE mo_radiation_general          ,ONLY: nbndlw, nbndsw

  USE mo_aes_sfc_indices            ,ONLY: nsfc_type, iwtr, iice

  USE mo_bcs_time_interpolation     ,ONLY: t_time_interpolation_weights,         &
       &                                   calculate_time_interpolation_weights

  USE mo_bc_greenhouse_gases        ,ONLY: bc_greenhouse_gases_time_interpolation
  USE mo_bc_sst_sic                 ,ONLY: get_current_bc_sst_sic_year, read_bc_sst_sic, &
    &                                      bc_sst_sic_time_interpolation
  USE mo_bc_solar_irradiance        ,ONLY: read_bc_solar_irradiance, ssi_time_interpolation
  USE mo_bc_ozone                   ,ONLY: read_bc_ozone
  USE mo_bc_aeropt_kinne            ,ONLY: read_bc_aeropt_kinne
  USE mo_bc_anthro_emission         ,ONLY: get_current_bc_anthro_emission_year, &
       &                                   read_bc_anthro_emission, bc_anthro_emission_time_interpolation
  USE mo_bc_aeropt_volc             ,ONLY: read_bc_aeropt_volc

  ! for 6hourly sst and ice data
  USE mo_time_config,          ONLY: time_config
  USE mo_aes_phy_init,         ONLY: sst_intp, sic_intp

  IMPLICIT NONE
  PRIVATE
  PUBLIC :: aes_phy_bcs
  CHARACTER(len=*), PARAMETER :: thismodule = 'mo_aes_phy_bcs'

  REAL(wp), ALLOCATABLE  :: sst_dat(:,:,:,:)
  REAL(wp), ALLOCATABLE  :: sic_dat(:,:,:,:)

CONTAINS
  !>
  !! SUBROUTINE aes_phy_bcs
  !!
  !! This subroutine is called in the time loop of the model and serves
  !! to prepare the boundary conditions for the AES physics.
  !!
  !! This routine contains all time dependent preparations that are valid
  !! for the whole globe and need to be done outside of the loop over
  !! rows, in which the aes_phy_main routine is called for each row
  !! of the block.
  !!
  !! Note that each call of this subroutine deals with a single grid
  !! with index jg rather than the entire grid tree.

  SUBROUTINE aes_phy_bcs( patch        ,&! in
    &                     mtime_old,    &
    &                     dtadv_loc    ) ! out

    USE mo_sea_ice_nml,        ONLY: Tf

    ! Arguments

    TYPE(t_patch)  , TARGET   ,INTENT(in)    :: patch          !< description of this grid
    TYPE(datetime)            ,INTENT(in)    :: mtime_old
    REAL(wp)                  ,INTENT(in)    :: dtadv_loc      !< timestep of advection and physics on this grid

    ! Local variables
    !
    TYPE(datetime), SAVE            :: radtime_domains(max_dom)

    TYPE(timedelta)                 :: td_radiation_offset

    REAL(wp)                                 :: dsec           !< [s] time increment of datetime_radtran wrt. datetime
    REAL(wp)                                 :: dtrad_loc      !< [s] time local radiation time step

    REAL(wp)                                 :: time_of_day_rt, orbit_date_rt
    REAL(wp)                                 :: rasc_sun, decl_sun, dist_sun

    REAL(wp)                                 :: ssi(nbndsw), tsi

    LOGICAL                                  :: luse_rad       !< use LW radiation
    LOGICAL                                  :: ltrig_rad      !< trigger for LW radiative transfer computation
    LOGICAL                                  :: l_filename_year   !< determine if the year-dependent aerosol data will be read

    LOGICAL                                  :: ghg_time_interpol_already_done

    TYPE(t_time_interpolation_weights), SAVE :: current_time_interpolation_weights
    TYPE(t_time_interpolation_weights), SAVE :: radiation_time_interpolation_weights

    LOGICAL, ALLOCATABLE                     :: mask_sftof(:,:)

    !CHARACTER(*), PARAMETER :: method_name = "aes_phy_bcs"

    INTEGER          :: jc, jb, jg,  jcs, jce, jbs, jbe
    TYPE(t_aes_phy_field) , POINTER    :: field

    jg        =  patch%id ! grid index

    !-------------------------------------------------------------------------
    ! Prepare some global parameters or parameter arrays
    !-------------------------------------------------------------------------

    ! interpolation weights for linear interpolation
    ! of monthly means onto the actual integration time step
    current_time_interpolation_weights = calculate_time_interpolation_weights(mtime_old)

    ! Read and interpolate in time monthly mean SST for AMIP simulations...
    ! ... or use the 6hourly-prescribed profiles (one per physical domain)
    ! SST is needed for turbulent vertical fluxes and for radiation.
    !
    IF (aes_phy_tc(jg)%dt_rad > dt_zero .OR. aes_phy_tc(jg)%dt_vdf > dt_zero) THEN
      !
      IF (aes_phy_config(jg)%lamip) THEN
       field => prm_field(jg)
       !$ACC DATA PRESENT(field)
       IF (iwtr <= nsfc_type .OR. iice <= nsfc_type) THEN
        !
        IF (.NOT.  ANY(aes_phy_config(:)%lsstice)) THEN
          IF (mtime_old%date%year /= get_current_bc_sst_sic_year()) THEN
            CALL read_bc_sst_sic(mtime_old%date%year, patch)
          END IF
          ALLOCATE(mask_sftof(SIZE(field%sftof,1), SIZE(field%sftof,2)))
          jbs = 1; jbe = SIZE(field%sftof, 2)
          jcs = 1; jce = SIZE(field%sftof, 1)
          !$ACC DATA CREATE(mask_sftof)
          !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
          !$ACC LOOP GANG VECTOR COLLAPSE(2)
          DO jb = jbs, jbe
            DO jc = jcs, jce
              mask_sftof(jc, jb) = field%sftof(jc,jb) > 0._wp
            END DO
          END DO
          !$ACC END PARALLEL
          CALL bc_sst_sic_time_interpolation(current_time_interpolation_weights , &
            &                                field%ts_tile(:,:,iwtr)            , &
            &                                field%seaice (:,:)                 , &
            &                                field%siced  (:,:)                 , &
            &                                patch                              , &
            &                                mask_sftof                         , &
            &                                .FALSE., lopenacc = .TRUE. )
          !$ACC WAIT(1)
          !$ACC END DATA
          DEALLOCATE(mask_sftof)

        ELSE
          !
          ! Interpolate 6-hourly sst values
          CALL sst_intp(jg)%intp(time_config%tc_current_date, sst_dat, lacc=.TRUE.)
          jbs = LBOUND(field%ts_tile, 2); jbe = UBOUND(field%ts_tile, 2)
          jcs = LBOUND(field%ts_tile, 1); jce = UBOUND(field%ts_tile, 1)

          !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
          !$ACC LOOP GANG VECTOR COLLAPSE(2)
          DO jb = jbs, jbe
            DO jc = jcs, jce
              IF (sst_dat(jc,1,jb,1) > 0.0_wp .AND. field%sftof(jc,jb) > 0._wp) THEN
                field%ts_tile(jc,jb,iwtr) = sst_dat(jc,1,jb,1)
              END IF
            END DO
          END DO
          !$ACC END PARALLEL
          !
          ! Interpolate 6-hourly sic values
          CALL sic_intp(jg)%intp(time_config%tc_current_date, sic_dat, lacc=.TRUE.)

          jbs = LBOUND(field%seaice, 2); jbe = UBOUND(field%seaice, 2)
          jcs = LBOUND(field%seaice, 1); jce = UBOUND(field%seaice, 1)
          !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
          !$ACC LOOP GANG VECTOR COLLAPSE(2)
          DO jb = jbs, jbe
            DO jc = jcs, jce
              IF (field%sftof(jc,jb) > 0._wp) THEN
                field%seaice(jc,jb) = sic_dat(jc,1,jb,1)   !160:164
                field%seaice(jc,jb) = MERGE(0.99_wp, field%seaice(jc,jb),  &
                                                & field%seaice(jc,jb) > 0.99_wp)
                field%seaice(jc,jb) = MERGE(0.0_wp, field%seaice(jc,jb),  &
                                                & field%seaice(jc,jb) <= 0.01_wp)
                field%ts_tile(jc,jb,iwtr) = MERGE(Tf+273.15_wp, MAX(field%ts_tile(jc,jb,iwtr), Tf+273.15_wp), &
                                                & field%seaice(jc,jb) > 0.0_wp)
              ELSE
                field%seaice(jc,jb) = 0.0_wp
              END IF
            END DO
          END DO
          !$ACC END PARALLEL

          ! set ice thickness
          jbs = LBOUND(field%siced, 2); jbe = UBOUND(field%siced, 2)
          jcs = LBOUND(field%siced, 1); jce = UBOUND(field%siced, 1)
          !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
          !$ACC LOOP GANG VECTOR COLLAPSE(2)
          DO jb = jbs, jbe
            DO jc = jcs, jce
              IF (field%seaice(jc,jb) > 0.0_wp) THEN
                field%siced(jc,jb) = MERGE(2.0_wp, 1.0_wp, patch%cells%center(jc,jb)%lat > 0.0_wp)
              ELSE
                field%siced(jc,jb) = 0.0_wp
              END IF
            END DO
          END DO
          !$ACC END PARALLEL
        !
        END IF
       END IF
        ! The ice model should be able to handle different thickness classes,
        ! but for AMIP we only use one ice class.
        IF (iice <= nsfc_type) THEN
          jbs = LBOUND(field%conc, 3); jbe = UBOUND(field%conc, 3)
          jcs = LBOUND(field%conc, 1); jce = UBOUND(field%conc, 1)
          !$ACC PARALLEL DEFAULT(PRESENT) ASYNC(1)
          !$ACC LOOP GANG VECTOR COLLAPSE(2)
          DO jb = jbs, jbe
            DO jc = jcs, jce
              field%conc(jc,1,jb) = field%seaice(jc,jb)
              field%hi  (jc,1,jb) = field%siced (jc,jb)
            END DO
          END DO
          !$ACC END PARALLEL
        END IF
        !$ACC WAIT(1)
        !$ACC END DATA
      END IF
      !
    END IF

    ! IF radiation is used in this experiment (dt_rad>0):
    ! - luse_rad : Check whether radiative heating is used in this timestep
    ! - ltrig_rad: Check whether radiative transfer needs to be calculated
    IF (aes_phy_tc(jg)%dt_rad >  dt_zero) THEN
       luse_rad  = (aes_phy_tc(jg)%sd_rad <= mtime_old) .AND. &
            &      (aes_phy_tc(jg)%ed_rad >  mtime_old)
       ltrig_rad = isCurrentEventActive(aes_phy_tc(jg)%ev_rad,mtime_old)
    ELSE
       luse_rad  = .FALSE.
       ltrig_rad = .FALSE.
    END IF

    IF (luse_rad .and. ltrig_rad) THEN

      ! quantities needed for the radiative transfer only

      ! [s] local time step of radiation
      dtrad_loc = getTotalSecondsTimeDelta(aes_phy_tc(jg)%dt_rad,mtime_old)

      ! [s] time increment for zenith angle
      dsec = 0.5_wp*(dtrad_loc - dtadv_loc)
      CALL mtime_timedelta_from_fseconds(REAL(dsec, dp), mtime_old, td_radiation_offset)

      ! Set the time instance datetime_radtran for the zenith angle to be used
      ! in the radiative transfer. All other input for the radiative transfer
      ! is for datetime, i.e. the start date and time of the current timestep.
      radtime_domains(jg) = mtime_old + td_radiation_offset

      ! interpolation weights for linear interpolation
      ! of monthly means onto the radiation time step
      radiation_time_interpolation_weights = calculate_time_interpolation_weights(radtime_domains(jg))


      ! Orbit parameters
      !
      ! time_of_day_rt = time of day of the Julian date in radian, from -pi to +pi, of the given date/time
      ! orbit_date_rt  = fractional Julian day of the given date/time
      CALL get_orbit_times(aes_rad_config(jg)%l_orbvsop87, radtime_domains(jg),     &
           &               aes_rad_config(jg)%lyr_perp, aes_rad_config(jg)%yr_perp, &
           &               time_of_day_rt, orbit_date_rt)
      !
      ! rasc_sun = right ascension of the sun in radian
      ! decl_sun = declination of the sun in radian
      ! dist_sun = sun earth distance in astronomical units
      IF (aes_rad_config(jg)% l_orbvsop87) THEN
        CALL orbit_vsop87 (orbit_date_rt, rasc_sun, decl_sun, dist_sun)
      ELSE
        CALL orbit_kepler (aes_rad_config(jg)%cecc, aes_rad_config(jg)%cobld, aes_rad_config(jg)%clonp, &
             &             orbit_date_rt, rasc_sun, decl_sun, dist_sun)
      END IF


      ! Spectral solar irradiation at the current time and sun earth distance
      !
      ! set ssi in band index order used in swflux_14band_cmip6_1850-2299-v3.2.nc
      !
      SELECT CASE (aes_rad_config(jg)% isolrad)
      CASE (1)
        ! variable tsi and ssi(:) at 1 AU sun earth distance from an external file with monthly data
        CALL read_bc_solar_irradiance(mtime_old%date%year,.TRUE.)
        ! interpolate from the monthly data points to the current radiation time
        CALL ssi_time_interpolation(radiation_time_interpolation_weights,tsi,ssi)
      CASE (2)
        ! constant tsi and ssi(:) at 1 AU sun earth distance for CMIP6 pre-industrial control simulation
        ssi = ssi_cmip6_picontrol
      END SELECT
      !
      ! adjust the indexing of bands from the data sources to that of the radiation model
      ! bands ordered from lowest to highest wavenumbers:
      ! - external sources, as used above                    : 14, 1, ..., 13
      ! - in the model constants file rrtmgp-gas-sw-g112.nc  : 1, ..., 14
      !
      ! attention: the wavenumber ranges do not fit exactly for the bands near the ends of the spectrum:
      !
      !   source band index !      14        !        1      ! ... !      13         !
      !   ----------------- ! -------------- ! ------------- ! --- ! --------------- !
      !   wavenumber range  ! *100* - *2600* ! *2600* - 3250 ! ... ! 38000 - *83333* !
      !
      !   model  band index !       1        !        2      ! ... !      14         !
      !   ----------------- ! -------------- ! ------------- ! --- ! --------------- !
      !   wavenumber range  ! *820* - *2680* ! *2680* - 3250 ! ... ! 38000 - *50000* !
      !
      ! these deviations are ignored here, and data are adopted as provided:
      ssi_radt(   1,jg) = ssi(  14)
      ssi_radt(2:14,jg) = ssi(1:13)
      !
      ! adjust to the current sun earth distance (/dist_sun**2), and apply the external scaling factor (*fsolrad)
      ssi_radt(:,jg) = ssi_radt(:,jg) / dist_sun**2 * aes_rad_config(jg)%fsolrad


      ! Solar zenith angle and daylight fraction
      !
      ! (1) zenith angle depending on longitude, latitude and time (l_sph_symm_irr = .FALSE.)
      !
      ! (a) with diurnal cycle (ldiur = .TRUE.)
      ! - cosmu0      = cos(solar zenith angle) at a cell position
      ! - daylght_frc = day(=1) / night(=0) indicator at a cell position
      !
      ! (b) without diurnal cycle (ldiur = .FALSE.)
      ! - cosmu0      = average cos(solar zenith angle) along the daylight section
      !                 on the latitude circle at a cell position
      ! - daylght_frc = fraction of length of the daylight section on a latitude circle
      !                 wrt. to the full latitude circle length across a cell position
      !
      ! (2) zenith angle independent of longitude and latitude  (l_sph_symm_irr = .TRUE.)
      !
      ! (a) with diurnal cycle (ldiur = .TRUE.)
      ! - cosmu0      = cos(solar zenith angle) at (0degE,0degN) for all longitudes and latitudes
      ! - daylght_frc = day(=1) / night(=0) indicator
      !
      ! (b) without diurnal cycle (ldiur = .FALSE.)
      ! - cosmu0      = cos(42.05deg*pi/180deg)  (why?)
      ! - daylght_frc = 1 indicating daytime everywhere
      !
      CALL solar_parameters(decl_sun,        time_of_day_rt,  &
           &                aes_rad_config(jg)%ldiur,         &
           &                aes_rad_config(jg)%l_sph_symm_irr,&
           &                patch,                            &
           &                prm_field(jg)%cosmu0,             &
           &                prm_field(jg)%daylght_frc,        &
           &                lacc=.TRUE.                       )


      ! ozone concentration
      IF   (      aes_rad_config(jg)% irad_o3 ==  4 &       ! constant in time
           & .OR. aes_rad_config(jg)% irad_o3 ==  6 &       ! climatological annual cycle defined by monthly data
           & .OR. aes_rad_config(jg)% irad_o3 ==  5 &       ! transient monthly means
           & .OR. aes_rad_config(jg)% irad_o3 == 10 ) THEN  ! coupled to ART
        CALL read_bc_ozone(mtime_old%date%year, patch, aes_rad_config(jg)%irad_o3, &
        &                  opt_from_coupler=is_coupled_to_o3(), lacc=.TRUE.)
      END IF


      ! irad_aero==12: tropospheric background aerosol (Kinne)
      ! irad_aero==13: transient tropospheric aerosol  (Kinne)
      !   - including anthropogenic
      ! irad_aero==18: tropospheric background aerosol (Kinne)
      !   + stratospheric aerosols
      !   + simple plumes
      ! irad_aero==19: tropospheric background aerosol (Kinne)
      !   - no stratospheric aerosols
      !   + simple plumes (analytical, nothing to be read here, initialization
      !   see init_aes_phy (mo_aes_phy_init)) the file name of the Kinne
      !   aerosols must not contain a year and the data must contain the
      !   natural background (Kinne of 1850)
      IF (aes_rad_config(jg)% irad_aero == 13) THEN
        l_filename_year = .TRUE.
        CALL read_bc_aeropt_kinne(mtime_old, patch, l_filename_year, nbndlw, nbndsw, &
        &                         opt_from_coupler=is_coupled_to_aero())
      END IF
      IF (aes_rad_config(jg)% irad_aero == 12 .OR. &
        & aes_rad_config(jg)% irad_aero == 18 .OR. &
        & aes_rad_config(jg)% irad_aero == 19) THEN

        l_filename_year = .FALSE.
        CALL read_bc_aeropt_kinne(mtime_old, patch, l_filename_year, nbndlw, nbndsw, &
        &                        opt_from_coupler=is_coupled_to_aero())
      END IF

      IF (aes_rad_config(jg)% irad_aero == 18) THEN
         CALL read_bc_aeropt_volc(mtime_old, nbndlw, nbndsw)
      END IF

      ! greenhouse gas concentrations, assumed constant in horizontal dimensions
      ghg_time_interpol_already_done = .FALSE.
      IF  ( aes_rad_config(jg)%irad_co2   == 3 .OR. &
          & aes_rad_config(jg)%irad_ch4   == 3 .OR. &
          & aes_rad_config(jg)%irad_ch4   ==13 .OR. &
          & aes_rad_config(jg)%irad_n2o   == 3 .OR. &
          & aes_rad_config(jg)%irad_n2o   ==13 .OR. &
          & aes_rad_config(jg)%irad_cfc11 == 3 .OR. &
          & aes_rad_config(jg)%irad_cfc12 == 3      ) THEN
        CALL bc_greenhouse_gases_time_interpolation(mtime_old)
        ghg_time_interpol_already_done = .TRUE.
      END IF
    END IF ! luse_rad .and. ltrig_rad

    ! co2 concentration for carbon cycle
    IF  ( ccycle_config(jg)%iccycle  == 2 .AND. &       ! c-cycle is used with prescribed co2 conc.
        & ccycle_config(jg)%ico2conc == 4 .AND. &       ! co2 conc. is read from scenario file
        & .NOT. ghg_time_interpol_already_done  ) THEN  ! time interpolation still to be done
      CALL bc_greenhouse_gases_time_interpolation(mtime_old)
    END IF

    IF  ( ccycle_config(jg)%iccycle  == 1 .AND. &       ! c-cycle with interactive atmospheric co2
        & ccycle_config(jg)%lanthro) THEN               ! and anthropogenic emissions
        IF (mtime_old%date%year /= get_current_bc_anthro_emission_year()) THEN
          CALL read_bc_anthro_emission(mtime_old%date%year, patch)
        END IF
        CALL bc_anthro_emission_time_interpolation(current_time_interpolation_weights, &
          &                                        prm_field(jg)%fco2ant(:,:),         &
          &                                        patch                        )
    END IF

  END SUBROUTINE aes_phy_bcs

END MODULE mo_aes_phy_bcs
