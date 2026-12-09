! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! compute top of atmosphere solar irradiance reduction due to solar eclipses
! the reduction is applied in place on solar constant * cosmu

MODULE mo_eclipse

  USE mo_kind,               ONLY: dp, wp, i8
  USE mo_exception,          ONLY: finish, message
  USE mo_run_config,         ONLY: msg_level
  USE mo_util_string,        ONLY: int2string, real2string
#ifndef __SINGLE_PRECISION
  USE mo_read_netcdf_broadcast_2, ONLY: netcdf_open_input, netcdf_close, &
      & netcdf_read_1d, netcdf_dimlen
#endif
  USE mo_math_constants,     ONLY: pi
  USE mtime,                 ONLY:  datetime, datetimetoString, setCalendar,      &
      & max_datetime_str_len, no_of_ms_in_a_day,      &
      & julianday, newJulianday,newTimedelta,         &
      & timedelta, proleptic_gregorian, julianDelta,  &
      & CalendarType, deallocateJulianDay,            &
      & getJulianDayFromDatetime,  &
      & OPERATOR(-), OPERATOR(+), OPERATOR(>), ASSIGNMENT(=)

  IMPLICIT NONE
  PRIVATE

  CHARACTER(len=10), PARAMETER :: str_module = 'mo_eclipse'

  PUBLIC :: check_eclipse, run_eclipse, finish_eclipse

  ! hold constants for one eclipse.
  TYPE t_bessel
    REAL(dp) :: delta_T ! difference TT and UT (terrestrial time and universal time)
    REAL(dp) :: t0      ! full hour closest to time of greates eclipse
    REAL(dp) :: tan_f1
    REAL(dp) :: x(4)
    REAL(dp) :: y(4)
    REAL(dp) :: d(4)  ! only deg 2
    REAL(dp) :: mu(4) ! only deg 2
    REAL(dp) :: l1(4) ! only deg 2
    !REAL(dp) :: l2(4) ! only deg 2
    REAL(dp) :: jul_start
    REAL(dp) :: jul_stop
    REAL(dp) :: jul_t0
  END TYPE t_bessel

  ! hold coordinates of shadow axis for a given time.
  ! Updated every radheat timestep if an eclipse is taking place
  TYPE t_bessel_coord
    REAL(dp) :: x
    REAL(dp) :: y
    REAL(dp) :: d
    REAL(dp) :: mu
    REAL(dp) :: l1
    REAL(dp) :: dt
  END TYPE t_bessel_coord

  TYPE t_loc
    INTEGER :: npoints
    ! coordinates in bessel's coordinates (Time dependent!)
    REAL(dp), DIMENSION(:), ALLOCATABLE :: Xi
    REAL(dp), DIMENSION(:), ALLOCATABLE :: Eta
    REAL(dp), DIMENSION(:), ALLOCATABLE :: Ceta
  END TYPE t_loc


  REAL(dp), PARAMETER :: earth_eqradius = 6.378137e6_dp
  REAL(dp), PARAMETER :: earth_polradius = 6.356752e6_dp
  REAL(dp), PARAMETER :: ecc_2 = 0.0818192_dp**2     ! earth ellipsoid eccentricity squared
  REAL(dp), PARAMETER :: moon_radius = 0.2725076_dp   ! relative lunar radius
  REAL(dp), PARAMETER :: sun_radius = 6.957e8_dp / earth_eqradius ! solar radius (IAU Res. B3)
  REAL(dp), PARAMETER :: sideral_conversion = 1.00273781191135448_dp
  REAL(dp), PARAMETER :: deg2rad = PI / 180._dp

  ! save bessel coefficients for the eclipses during forecast time
  TYPE(t_bessel), ALLOCATABLE, SAVE :: bessel_coefs(:)
  LOGICAL, SAVE :: eclipse_present ! boolean to indicate if anything should be done...

CONTAINS
  !!!!!!!!!!!!!!!!!!!!! init subroutines !!!!!!!!!!!!!!!!!!!!!
  !!!                                                      !!!

  SUBROUTINE check_eclipse(startDate, endDate, dt_shift, besselFile)
    ! Check if eclipse will happen during this ICON run at all
    ! Call during init once
    ! read dates from file with besselian coefficients and compare to
    ! startdate -IAU and simulation end date
    ! if eclipse will happen, call read_besselian and allocate
    IMPLICIT NONE
    TYPE(datetime), POINTER :: startDate, endDate
    REAL(wp), INTENT(IN) :: dt_shift
    CHARACTER(len=*) :: besselFile
    TYPE(julianday), POINTER :: j1, j2
    TYPE(timedelta), POINTER :: tdelta, mtdelta
    INTEGER :: ncid, num_dates, next_ecl, ierr, ecl1, ecl2
    REAL(dp), ALLOCATABLE :: julian_vector(:)
    REAL(dp) :: jul1, jul2
    INTEGER(i8) :: tmp_i
    next_ecl = -1 ! index of next eclipse in besselFile

    eclipse_present = .FALSE.

    IF (calendartype() /= proleptic_gregorian) &
        CALL finish(str_module//'::check_eclipse', &
        ' Solar eclipses work only for proleptic Gregorian calendar. ')

    tmp_i = 0 ! because 0_i8 does not work with nfort
    j1 => newJulianday(tmp_i, tmp_i)
    j2 => newJulianday(tmp_i, tmp_i)

    tdelta => newTimedelta("PT3H")
    mtdelta => newTimedelta("-PT3H")

    CALL getJulianDayFromDatetime(startDate + mtdelta, j1)
    CALL getJulianDayFromDatetime(endDate + tdelta, j2)

    jul1 = REAL(j1%day,dp) + REAL(j1%ms,dp) / REAL(no_of_ms_in_a_day,dp)
    ! subtract IAU window - if present
    jul1 = jul1 + REAL(dt_shift,dp) / 86400._dp
    jul2 = REAL(j2%day,dp) + REAL(j2%ms,dp) / REAL(no_of_ms_in_a_day,dp)

#ifdef __SINGLE_PRECISION
    CALL finish(str_module//'::check_eclipse', &
        ' Single precision not supported for use_eclipse=.true.')
#else
    ncid = netcdf_open_input(trim(besselFile))
    num_dates =  netcdf_dimlen(ncid, "date")
    ALLOCATE(julian_vector(num_dates))

    CALL netcdf_read_1D(ncid, "julian_date"//repeat(" ", 9), fill_array=julian_vector)

    CALL check_period(jul1, jul2, julian_vector, ecl1, ecl2)
    IF (ecl1 > 0) THEN
      IF (msg_level >= 4) THEN
        CALL message(trim(str_module), &
            & " solar eclipse takes place within forecast period.")
      END IF
      CALL read_besselian(ecl1, ecl2, num_dates, ncid)
      eclipse_present = .TRUE.
    END IF ! an eclipse is present

    DEALLOCATE(julian_vector)
    ierr = netcdf_close(ncid)
#endif
  END SUBROUTINE check_eclipse


  SUBROUTINE check_period(ju1, ju2, ju_vector, ec1, ec2)
    REAL(dp), INTENT(IN) :: ju1, ju2
    REAL(dp), INTENT(IN) :: ju_vector(:)
    ! first and last index of eclipses taking place between ju1 and ju2
    INTEGER, INTENT(OUT) :: ec1, ec2
    INTEGER :: i_ecl, num_dates
    ec1 = -1
    ec2 = -1
    num_dates = size(ju_vector)

    ! some eclipses may be missing, the simulation period is not fully covered in the bessel file
    IF (ju1 < ju_vector(1) .OR. ju1 > ju_vector(num_dates)) &
        &  CALL message(str_module, ' WARNING: your simulation runs outside the coeff. time range.')

    DO i_ecl = 1,num_dates
      IF ((ju_vector(i_ecl) < ju2) .AND. (ju_vector(i_ecl) > ju1)) THEN
        IF (ec1 < 0) ec1 = i_ecl
        ec2 = i_ecl
      END IF
    END DO ! eclipse dates
  END SUBROUTINE check_period


  SUBROUTINE finish_eclipse()
    IMPLICIT NONE
    IF (allocated(bessel_coefs)) DEALLOCATE(bessel_coefs)
  END SUBROUTINE finish_eclipse


  SUBROUTINE read_besselian(ec1, ec2, num_ecl, ncid)
    ! in init, or after one eclipse is finished
    ! read coefficients for bessel approximation from netcdf
    ! and fill type(t_bessel) :: bessel_coefs [module variable]
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ec1,ec2, ncid, num_ecl
    REAL(dp) :: x0(num_ecl), x1(num_ecl), x2(num_ecl), x3(num_ecl)
    REAL(dp) :: y0(num_ecl), y1(num_ecl), y2(num_ecl), y3(num_ecl)
    REAL(dp) :: d0(num_ecl), d1(num_ecl), d2(num_ecl)
    REAL(dp) :: mu0(num_ecl), mu1(num_ecl), mu2(num_ecl)
    REAL(dp) :: l10(num_ecl), l11(num_ecl), l12(num_ecl)
    REAL(dp) :: tan_f1(num_ecl), dt(num_ecl), t0(num_ecl), jul_t0(num_ecl)
    INTEGER :: ie, num, i
    num = ec2 - ec1 + 1
    i=0

    IF (num > 0) THEN
      ALLOCATE(bessel_coefs(num))
    ELSE
      RETURN
    END IF
    ! 4 coefs
#ifdef __SINGLE_PRECISION
    CALL finish(str_module//'::check_eclipse', &
        ' cannot read netcdf when running in single precision.')
#else
    CALL netcdf_read_1D(ncid, "x0", fill_array=x0)
    CALL netcdf_read_1D(ncid, "x1", fill_array=x1)
    CALL netcdf_read_1D(ncid, "x2", fill_array=x2)
    CALL netcdf_read_1D(ncid, "x3", fill_array=x3)
    CALL netcdf_read_1D(ncid, "y0", fill_array=y0)
    CALL netcdf_read_1D(ncid, "y1", fill_array=y1)
    CALL netcdf_read_1D(ncid, "y2", fill_array=y2)
    CALL netcdf_read_1D(ncid, "y3", fill_array=y3)
    ! 3 coefs
    CALL netcdf_read_1D(ncid, "d0", fill_array=d0)
    CALL netcdf_read_1D(ncid, "d1", fill_array=d1)
    CALL netcdf_read_1D(ncid, "d2", fill_array=d2)
    CALL netcdf_read_1D(ncid, "mu0", fill_array=mu0)
    CALL netcdf_read_1D(ncid, "mu1", fill_array=mu1)
    CALL netcdf_read_1D(ncid, "mu2", fill_array=mu2)
    CALL netcdf_read_1D(ncid, "l10", fill_array=l10)
    CALL netcdf_read_1D(ncid, "l11", fill_array=l11)
    CALL netcdf_read_1D(ncid, "l12", fill_array=l12)
    ! scalar
    CALL netcdf_read_1D(ncid, "tan_f1", fill_array=tan_f1)
    CALL netcdf_read_1D(ncid, "dt", fill_array=dt)
    CALL netcdf_read_1D(ncid, "t0", fill_array=t0)
    CALL netcdf_read_1D(ncid, "jul_t0", fill_array=jul_t0)
#endif

    DO ie = ec1,ec2
      ! ie : iterate over eclipses during model run in
      ! eclipse inputfile. i counts the number of considered
      ! eclipses for this model run
      i = i + 1 ! == ie - ec1 +1 ?

      ! initialize...
      bessel_coefs(i)%x  = 0._dp
      bessel_coefs(i)%y  = 0._dp
      bessel_coefs(i)%d  = 0._dp
      bessel_coefs(i)%mu = 0._dp
      bessel_coefs(i)%l1 = 0._dp
      !bessel_coefs(i)%l2 = 0._dp
      bessel_coefs(i)%t0 = 0._dp
      bessel_coefs(i)%delta_T = 0._dp
      bessel_coefs(i)%tan_f1  = 0._dp

      ! x coefficients, polynom degree 3
      bessel_coefs(i)%x(1) = x0(ie)
      bessel_coefs(i)%x(2) = x1(ie)
      bessel_coefs(i)%x(3) = x2(ie)
      bessel_coefs(i)%x(4) = x3(ie)

      ! y coefficients
      bessel_coefs(i)%y(1) = y0(ie)
      bessel_coefs(i)%y(2) = y1(ie)
      bessel_coefs(i)%y(3) = y2(ie)
      bessel_coefs(i)%y(4) = y3(ie)

      ! d coefficients -> polynom degree 2
      bessel_coefs(i)%d(1) = d0(ie)
      bessel_coefs(i)%d(2) = d1(ie)
      bessel_coefs(i)%d(3) = d2(ie)

      ! mu coefficients
      bessel_coefs(i)%mu(1) = mu0(ie)
      bessel_coefs(i)%mu(2) = mu1(ie)
      bessel_coefs(i)%mu(3) = mu2(ie)

      ! l1 coefficients
      bessel_coefs(i)%l1(1) = l10(ie)
      bessel_coefs(i)%l1(2) = l11(ie)
      bessel_coefs(i)%l1(3) = l12(ie)

      ! scalars
      bessel_coefs(i)%tan_f1  = tan_f1(ie)
      bessel_coefs(i)%delta_T  = dt(ie)
      bessel_coefs(i)%t0  = t0(ie)
      bessel_coefs(i)%jul_t0 = jul_t0(ie)

      ! compute earliest start and latest stop of eclipse
      ! harcoded to \pm 3h before and after time of greatest eclipse
      bessel_coefs(i)%jul_start = bessel_coefs(i)%jul_t0 - 3._dp / 24._dp
      bessel_coefs(i)%jul_stop  = bessel_coefs(i)%jul_t0 + 3._dp / 24._dp

    END DO
  END SUBROUTINE read_besselian


  !!!!!!!!!!!!!!!!!!!!! run subroutines !!!!!!!!!!!!!!!!!!!!!
  !!!                                                     !!!

  SUBROUTINE run_eclipse(current_time, lat, lon, alt, cosmu, S0)
    ! processor local computation, inside block loop
    TYPE(datetime), TARGET, INTENT(IN) :: current_time
    TYPE(julianday), TARGET :: current_jd
    REAL(wp), INTENT(IN), DIMENSION(:) :: lat, lon, alt
    REAL(wp), INTENT(IN), DIMENSION(:) :: cosmu
    REAL(wp), INTENT(INOUT), DIMENSION(:) :: S0
    REAL(dp) :: S0_tmp(size(S0))
    INTEGER :: ie
    INTEGER :: npoints_tmp
    LOGICAL :: eclipse_now
    REAL(dp) :: time_real  ! current_time as julian date as float
    TYPE(t_bessel_coord) :: bcoord
    TYPE(t_loc) :: locat
    LOGICAL :: cosmu_msk(size(S0))

    ! run this everytime run_eclipse is called (radheat time step)
    eclipse_now = .FALSE.

    ! is there an eclipse sometime during this simulation?
    IF (eclipse_present) THEN
      CALL getJulianDayFromDatetime(current_time, current_jd)
      time_real   =  REAL(current_jd%day,dp) + REAL(current_jd%ms,dp) / REAL(no_of_ms_in_a_day,dp)

      eclipse_loop: DO ie = 1,size(bessel_coefs)
        IF ((time_real >= bessel_coefs(ie)%jul_start) .AND. (time_real <= bessel_coefs(ie)%jul_stop)) THEN
          eclipse_now = .TRUE.
          EXIT eclipse_loop
        END IF
      END DO eclipse_loop
    END IF

    IF (.NOT.eclipse_now)  THEN
      ! no eclipse? skip the rest!
      RETURN
    END IF

    IF (msg_level >= 15) &
        CALL message(str_module, " Eclipse found! julian day = "//real2string(time_real))

    CALL eval_polynom(bessel_coefs(ie), current_jd, bcoord)

    cosmu_msk = MERGE(.TRUE., .FALSE., cosmu > 0._dp)

    npoints_tmp = count(cosmu_msk,1) ! # gridpoints with daylight

    ! daylight in all gridcells, do not create copies
    IF (npoints_tmp == size(S0)) THEN
      ! S0_tmp needed, because cast of S0 to double is not possible
      ! in function call, because S0 is intent(inout) (in contrast to lat,lon,alt)
      ! we need a new variable to assign it to
      S0_tmp = REAL(S0,dp)
      CALL compute_obscuration(locat, bcoord, bessel_coefs(ie), &
          & S0_tmp, REAL(lat,dp), REAL(lon,dp), REAL(alt,dp))

      S0 = REAL(S0_tmp,wp)
      ! eclipse computation only if daylight present in gridcell
    ELSE IF (npoints_tmp > 0) THEN
      S0_tmp(1:npoints_tmp) = pack(REAL(S0,dp), cosmu_msk)
      CALL compute_obscuration(locat, bcoord, bessel_coefs(ie), &
          & S0_tmp(1:npoints_tmp),  &
          & pack(REAL(lat,dp), cosmu_msk), &
          & pack(REAL(lon,dp), cosmu_msk), &
          & pack(REAL(alt,dp), cosmu_msk))
      S0 = REAL(unpack(REAL(S0_tmp(1:npoints_tmp),wp), cosmu_msk, REAL(S0,wp)), wp)
    END IF
  END SUBROUTINE run_eclipse


  SUBROUTINE compute_obscuration(locat, bcoord, bs, S0, lat, lon, alt)
    IMPLICIT NONE
    TYPE(t_loc), INTENT(INOUT) :: locat
    TYPE(t_bessel), INTENT(IN) :: bs
    TYPE(t_bessel_coord) :: bcoord
    REAL(dp), INTENT(INOUT) :: S0(:) ! TSI modified for eclipse
    REAL(dp), INTENT(IN) :: lat(:), lon(:), alt(:)
    REAL(dp) :: z_sun, z_moon
    INTEGER :: npoints

    npoints = size(S0)

    CALL compute_z(bcoord%l1, bs% tan_f1, sun_radius, 1._dp, z_sun)
    CALL compute_z(bcoord%l1, bs% tan_f1, moon_radius, -1._dp, z_moon)

    locat%npoints = npoints
    CALL allocate_t_loc(locat, npoints)
    CALL geographicCoords_to_bessel(locat, bcoord, bs%delta_T, lat, lon, alt)

    CALL intersect_angular(z_moon, z_sun, moon_radius, sun_radius, locat, bcoord, S0)

    CALL deallocate_t_loc(locat)
  END SUBROUTINE compute_obscuration


  ELEMENTAL FUNCTION intersect(d, r1, r2) RESULT(intersection)
    ! computes the intersection of 2 circles with radii r1,r2
    ! and circle centers' distance d
    IMPLICIT NONE
    REAL(dp), INTENT(IN) :: d, r1, r2
    REAL(dp) :: intersection
    REAL(dp) :: r1_2, r2_2, q, h, S_1, S_2
    r1_2 = r1 * r1
    r2_2 = r2 * r2

    q = (r1_2 - r2_2 + d**2) / (2 * d)
    h = sqrt(r1_2 - q**2)

    S_1 = acos(q / r1) * r1_2
    S_2 = acos((d - q) / r2) * r2_2
    intersection = S_1 + S_2 - d * h
  END FUNCTION intersect


  SUBROUTINE intersect_angular(z_moon, z_sun, r_moon, r_sun, locat, bcoord, S0)
    ! computes abscured area fraction of the sun, between 0 and 1.
    IMPLICIT NONE
    REAL(dp), INTENT(IN) :: z_moon, z_sun, r_moon, r_sun
    TYPE(t_loc), INTENT(IN) :: locat
    TYPE(t_bessel_coord), INTENT(IN) :: bcoord
    REAL(dp), INTENT(INOUT) :: S0(:)
    REAL(dp) :: a_moon, a_sun ! angular sizes
    REAL(dp) :: d_moon, d_sun ! distance to point on earth
    REAL(dp) :: Ceta_moon, Ceta_sun, Xi, Eta
    REAL(dp) :: a_c2c ! angular distance suncenter - moon center
    INTEGER :: i
    REAL(dp) :: A(locat%npoints)

    DO i = 1,locat%npoints
      ! compute vectors from observer (Earth surface) to sun and moon
      Xi        = locat% Xi(i) - bcoord% x
      Eta       = locat% Eta(i) - bcoord% y
      Ceta_sun  = locat% Ceta(i) - z_sun
      Ceta_moon = locat% Ceta(i) - z_moon
      ! compute distances (! normalized by Earth radius !)
      d_sun     = sqrt(Xi**2 + Eta**2 + Ceta_sun**2)
      d_moon    = sqrt(Xi**2 + Eta**2 + Ceta_moon**2)

      ! compute angles of radii of sun and moon disk
      a_moon = r_moon / d_moon
      a_sun  = r_sun / d_sun
      ! compute angle between sun center and moon center a_c2c
      ! cos(a_c2c) = scalar product of sun and moon loc. vectors relative
      ! to observation point divided by the length of the relative loc. vectors
      a_c2c = acos((Ceta_sun * Ceta_moon + Xi * Xi + Eta * Eta) / (d_sun * d_moon))

      ! compute obscured fraction A
      IF (a_c2c <= (a_moon - a_sun)) THEN
        ! total eclipse
        A(i) = 1._wp
      ELSEIF ((a_c2c > (a_moon - a_sun)) .AND. (a_c2c < (a_moon + a_sun))) THEN
        ! partial eclipse
        A(i) = intersect(a_c2c, a_sun, a_moon)
        A(i) = A(i) / (pi * a_sun**2)
      ELSEIF (a_c2c <= (a_sun - a_moon)) THEN
        ! annular eclipse
        A(i) = (a_moon / a_sun)**2
      ELSE ! (a_sun + a_moon)<a_c2c
        ! no eclipse
        A(i) = 0._dp
      END IF
      A(i) = max(0._dp, min(A(i), 1._dp))
      S0(i) = (1._dp - A(i)) * S0(i)
    END DO
  END SUBROUTINE intersect_angular


  SUBROUTINE compute_z(l1, tan_f1, radius, sun_or_moon, d_o)
    ! isSun: false means isMoon! radius<1 means moon, moon is smaller than Earth
    ! called once per time step! (same for all grid cells)
    ! Compute the (besselian) z coordinate of the moon or the sun
    IMPLICIT NONE
    REAL(dp), INTENT(IN) :: l1
    REAL(dp), INTENT(IN) :: radius, tan_f1
    ! sun_or_moon is the sign of d_o_V1
    ! -1: compute z for the sun, +1: compute z for the moon
    REAL(dp), INTENT(IN) :: sun_or_moon
    REAL(dp), INTENT(OUT) :: d_o

    ! local vars
    REAL(dp) :: d_V1, d_o_V1

    d_V1 = l1 / tan_f1                ! distance from (x,y,0) to V1
    d_o_V1 = radius / tan_f1          ! distance from moon/sun to V1, f1 is VERY small
    d_o = d_V1 + sun_or_moon * d_o_V1 ! distance from (x,y,0) to sun or moon (z-coordinate)
    d_o = -1. * d_o                   ! z coordinate of sun or moon
  END SUBROUTINE compute_z


  SUBROUTINE geographicCoords_to_bessel(locat, bcoord, delta_T, lat, lon, alt)
    !if using eclipse, you need to provide lat and rho in a geocentric way!
    !lat, lon : radian. lat can be reduced latitude if Earth is ellipsoid
    !rho      : normalized radius by equatorial radius of Earth, ellipsoida radius
    !mu, d    : besselian elements
    !delta_T  : terrestrial time TT - universal time UT1. TT is has uniform time (no leap secs)
    IMPLICIT NONE
    TYPE(t_loc), INTENT(INOUT) :: locat
    TYPE(t_bessel_coord), INTENT(IN) :: bcoord
    REAL(dp), INTENT(IN) :: delta_T
    REAL(dp), INTENT(IN) :: lat(:), lon(:), alt(:)
    ! local vars
    REAL(dp) :: cos_phi, sin_phi, cos_theta
    REAL(dp) :: cos_d, sin_d, theta
    REAL(dp) :: deg_time
    INTEGER :: i
    REAL(dp) :: aux
    REAL(dp) :: rho
    REAL(dp) :: lat_r ! reduced latitude (ellipsoid earth)

    deg_time = 360._dp / 86400._dp ! degrees rotation per day [in seconds]
    cos_d   = cos(bcoord% d * deg2rad)
    sin_d   = sin(bcoord% d * deg2rad)
    aux     = deg2rad * (bcoord% mu - deg_time * delta_T * sideral_conversion)

    DO i = 1,locat%npoints

      ! assume spherical earth, otherwise rho and lat need to be computed on ellipsoid (commented SR)
      CALL compute_ellipsoid_lat(lat(i), alt(i), rho, lat_r)

      theta = aux + lon(i)
      ! precompute trigonometric expressions needed more than once
      cos_phi = cos(lat_r)
      sin_phi = sin(lat_r)
      cos_theta  = cos(theta)

      locat% Xi(i)   = rho * cos_phi * sin(theta)
      locat% Eta(i)  = rho * (sin_phi * cos_d - cos_phi * sin_d * cos_theta)
      locat% Ceta(i) = rho * (sin_phi * sin_d - cos_phi * cos_d * cos_theta)

    END DO
  END SUBROUTINE geographicCoords_to_bessel


  SUBROUTINE compute_ellipsoid_lat(lat, height, rho, lat_r)
    ! Compute the reduced (=geocentric) latitude lat_r and the distance to
    ! Earth's center rho for a given geographic latitude and altitude.
    IMPLICIT NONE
    REAL(dp),INTENT(IN) :: lat, height ! in
    REAL(dp), INTENT(OUT) :: rho, lat_r ! out
    REAL(dp) :: C, S ! loop local variables

    C = 1._dp / sqrt(1._dp - ecc_2 * sin(lat)**2)
    S = (1._dp - ecc_2) * C
    ! angle beetween eq. plane and location vector
    lat_r = atan2(((earth_eqradius * S + height) * tan(lat)),(earth_eqradius * C + height))
    rho = ((earth_eqradius * C + height) * cos(lat)) / (earth_eqradius * cos(lat_r))
  END SUBROUTINE compute_ellipsoid_lat


  SUBROUTINE eval_polynom(bessel, date_jd, bcoord)   ! once every radheat timestep
    IMPLICIT NONE
    TYPE(t_bessel), INTENT(IN) :: bessel
    TYPE(julianday), TARGET :: date_jd
    TYPE(t_bessel_coord), INTENT(INOUT) :: bcoord
    TYPE(julianday), POINTER :: jul_t0 => NULL()
    TYPE(juliandelta) :: jdiff
    INTEGER(i8) :: aux
    REAL(dp) :: dt

    aux = int((bessel%jul_t0 - floor(bessel%jul_t0, kind=i8)) * 3600 * 24 * 1000, kind=i8)
    jul_t0 => NewJulianDay(floor(bessel%jul_t0, kind=i8), aux)

    jdiff = date_jd - jul_t0
    dt =  jdiff%day / 24._dp + jdiff%ms / (1000._dp * 3600._dp) + bessel%delta_T / 3600._dp ! decimal hours
    bcoord%dt = dt

    ! compute x, y, d, mu, l1
    bcoord% x  = bessel%x(1) + bessel%x(2) * dt + bessel%x(3) * dt**2 + bessel%x(4) * dt**3
    bcoord% y  = bessel%y(1) + bessel%y(2) * dt + bessel%y(3) * dt**2 + bessel%y(4) * dt**3
    bcoord% d  = bessel%d(1) + bessel%d(2) * dt + bessel%d(3) * dt**2 + bessel%d(4) * dt**3 ! degrees
    bcoord% mu = bessel%mu(1) + bessel%mu(2) * dt + bessel%mu(3) * dt**2 + bessel%mu(4) * dt**3
    bcoord% l1 = bessel%l1(1) + bessel%l1(2) * dt + bessel%l1(3) * dt**2 + bessel%l1(4) * dt**3

    CALL deallocateJulianDay(jul_t0)
  END SUBROUTINE eval_polynom


  SUBROUTINE allocate_t_loc(locat, npoints)
    IMPLICIT NONE
    TYPE(t_loc), INTENT(INOUT) :: locat
    INTEGER, INTENT(IN) :: npoints
    locat%npoints = npoints
    ALLOCATE(locat%Xi(npoints))
    ALLOCATE(locat%Eta(npoints))
    ALLOCATE(locat%Ceta(npoints))
  END SUBROUTINE allocate_t_loc


  SUBROUTINE deallocate_t_loc(locat)
    IMPLICIT NONE
    TYPE(t_loc), INTENT(INOUT) :: locat
    IF (allocated(locat%Xi))   DEALLOCATE(locat%Xi)
    IF (allocated(locat%Eta))  DEALLOCATE(locat%Eta)
    IF (allocated(locat%Ceta)) DEALLOCATE(locat%Ceta)
  END SUBROUTINE deallocate_t_loc


  !!!!!!!!!!!! DEBUGGING SR !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !SUBROUTINE print_t_bessel(bessel)
  !  IMPLICIT NONE
  !  TYPE(t_bessel), INTENT(IN) :: bessel
  !  IF (msg_level >= 15) THEN
  !    ! print only first coefficient if there are more than one
  !    ! should be enough for debugging.
  !    CALL message(str_module, "x(1) = " // real2string(bessel%x(1)))
  !    CALL message(str_module, "y(1) = " // real2string(bessel%y(1)))
  !    CALL message(str_module, "d(1) = " // real2string(bessel%d(1)))
  !    CALL message(str_module, "mu(1) = " // real2string(bessel%mu(1)))
  !    CALL message(str_module, "l1(1) = " // real2string(bessel%l1(1)))
  !    CALL message(str_module, "tan_f1 = " // real2string(bessel%tan_f1))
  !    CALL message(str_module, "t0 = " // real2string(bessel%t0))
  !    CALL message(str_module, "jul_start = " // real2string(bessel%jul_start))
  !    CALL message(str_module, "jul_stop = " // real2string(bessel%jul_stop))
  !    CALL message(str_module, "jul_t0 = "  // real2string(bessel%jul_t0))
  !    CALL message(str_module, "delta_T = " // real2string(bessel%delta_T))
  !  END IF
  !END SUBROUTINE print_t_bessel

  !SUBROUTINE print_t_bessel_coord(bcoord)
  !  IMPLICIT NONE
  !  TYPE(t_bessel_coord), INTENT(IN) :: bcoord
  !  IF (msg_level >= 15) THEN
  !    CALL message(str_module, "x= " // real2string(bcoord% x))
  !    CALL message(str_module, "y= " // real2string(bcoord% y))
  !    CALL message(str_module, "d= " // real2string(bcoord% d))
  !    CALL message(str_module, "mu= " // real2string(bcoord% mu))
  !    CALL message(str_module, "l1= " // real2string(bcoord% l1))
  !    CALL message(str_module, "dt= " // real2string(bcoord% dt))
  !  END IF
  !END SUBROUTINE print_t_bessel_coord

END MODULE mo_eclipse
