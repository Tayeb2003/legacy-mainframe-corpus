! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

!/// @file
!/// Fortran counterpart of icon_f2c_basic_types.hpp.
!/// Defines the working precision kind, C-compatible math types (TangVec),
!/// and the f2c type-kind integer constants used for array descriptor tagging.

MODULE mo_ragnarok_f2c_basic_types
  USE ISO_C_BINDING, ONLY: c_int, c_float, c_double
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: wp
  PUBLIC :: t_f2c_kind
  PUBLIC :: f2c_kind_values
  PUBLIC :: f2c_index_shift

  ! Working precision - mirrors the Real alias in common/real.hpp.
#ifdef __SINGLE_PRECISION
  INTEGER, PARAMETER :: wp = c_float
#else
  INTEGER, PARAMETER :: wp = c_double
#endif

  ! The ICON math types are not redefined here;
  ! we rely on their C representations for interoperability.
  ! We never use the Fortran type definitions in ragnarok.
  !
  ! cartesian coordinates
  !TYPE, BIND(C) :: t_cartesian_coordinates
  !  REAL(wp) :: x(3)
  !END TYPE t_cartesian_coordinates
  !
  ! geographical coordinates
  !TYPE, BIND(C) :: t_geographical_coordinates
  !  REAL(wp) :: lon
  !  REAL(wp) :: lat
  !END TYPE t_geographical_coordinates
  !
  ! the two coordinates on the tangent plane
  !TYPE, BIND(C) :: t_tangent_vectors
  !  REAL(wp) :: v1
  !  REAL(wp) :: v2
  !END TYPE t_tangent_vectors
  !

  INTEGER(c_int), PARAMETER :: undef_        = 0
  INTEGER(c_int), PARAMETER :: c_bool_       = 1
  INTEGER(c_int), PARAMETER :: c_int_        = 2
  INTEGER(c_int), PARAMETER :: c_float_      = 3
  INTEGER(c_int), PARAMETER :: c_double_     = 4
  INTEGER(c_int), PARAMETER :: cart_c_float  = 5
  INTEGER(c_int), PARAMETER :: geoc_c_float  = 6
  INTEGER(c_int), PARAMETER :: tanv_c_float  = 7
  INTEGER(c_int), PARAMETER :: cart_c_double = 8
  INTEGER(c_int), PARAMETER :: geoc_c_double = 9
  INTEGER(c_int), PARAMETER :: tanv_c_double = 10
  INTEGER(c_int), PARAMETER :: cart_c_wp_ = MERGE(cart_c_float, cart_c_double, wp == c_float)
  INTEGER(c_int), PARAMETER :: geoc_c_wp_ = MERGE(geoc_c_float, geoc_c_double, wp == c_float)
  INTEGER(c_int), PARAMETER :: tanv_c_wp_ = MERGE(tanv_c_float, tanv_c_double, wp == c_float)

  ! Integer type-kind identifiers - mirrors the f2c_typekind<T> specialisations
  ! in icon_f2c_basic_types.hpp.
  TYPE, BIND(c) :: t_f2c_kind
    INTEGER(c_int) :: undef     = undef_
    INTEGER(c_int) :: c_bool    = c_bool_
    INTEGER(c_int) :: c_int     = c_int_
    INTEGER(c_int) :: c_float   = c_float_
    INTEGER(c_int) :: c_double  = c_double_
    INTEGER(c_int) :: cart_c_wp = cart_c_wp_
    INTEGER(c_int) :: geoc_c_wp = geoc_c_wp_
    INTEGER(c_int) :: tanv_c_wp = tanv_c_wp_
  END TYPE t_f2c_kind
  TYPE(t_f2c_kind), PARAMETER :: f2c_kind_values = t_f2c_kind()

CONTAINS

  ! Fortran 1-based index -> ragnarok 0-based index
  PURE ELEMENTAL FUNCTION f2c_index_shift(idx) RESULT(c_idx)
    INTEGER, INTENT(IN) :: idx
    INTEGER(c_int) :: c_idx
    c_idx = INT(idx, c_int) - 1_c_int
  END FUNCTION f2c_index_shift

END MODULE mo_ragnarok_f2c_basic_types
