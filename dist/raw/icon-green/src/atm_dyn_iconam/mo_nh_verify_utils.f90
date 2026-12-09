! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

MODULE mo_nh_verify_utils

#ifdef __USE_ICON4PY
  USE mo_kind,                ONLY: wp
  USE mo_exception,           ONLY: message, message_text, finish
  USE mo_sync,                ONLY: global_max, global_min, global_sum

#endif

  IMPLICIT NONE

  PRIVATE

#ifdef __USE_ICON4PY

  PUBLIC :: verify_field_wp, print_verify_header, print_verify_footer

  CONTAINS

  SUBROUTINE verify_field_wp(field_name, field_ref, field, i_start, i_end, opt_atol, opt_rtol)

    CHARACTER(LEN=*), INTENT(IN) :: field_name

    REAL(wp), INTENT(IN) :: field_ref(:,:), field(:,:)

    INTEGER, INTENT(IN) :: i_start, i_end

    REAL(wp), INTENT(IN),OPTIONAL :: opt_atol, opt_rtol

    LOGICAL :: is_close
    INTEGER :: is_close_count
    INTEGER :: i1, i2, m1, m2
    INTEGER :: i_max_abs_err1, i_max_abs_err2
    INTEGER :: i_max_rel_err1, i_max_rel_err2
    INTEGER :: m_global, m_local
    REAL(wp) :: atol, rtol
    REAL(wp) :: rel_err, max_rel_err, rel_mse, abs_mse
    REAL(wp) :: abs_err, max_abs_err
    REAL(wp) :: max_ref, max_field
    REAL(wp) :: min_ref, min_field

    CHARACTER(LEN=8) :: is_close_str

    IF( PRESENT(opt_atol) ) THEN
      atol = opt_atol
    ELSE
      atol = 1.0e-08_wp
    ENDIF

    IF( PRESENT(opt_rtol) ) THEN
      rtol = opt_rtol
    ELSE
      rtol = 1.0e-05_wp
    ENDIF

    m1 = SIZE(field_ref, 1)
    m2 = SIZE(field_ref, 2)

    IF( m1 /= SIZE(field, 1)) THEN
      CALL finish ("verify_field_wp", 'm1 not consistent for '//field_name)
    END IF
    IF( m2 /= SIZE(field, 2)) THEN
      CALL finish ("verify_field_wp", 'm2 not consistent for '//field_name)
    END IF

    is_close = .TRUE.
    is_close_count = 0
    max_abs_err = 0.0_wp
    max_rel_err = 0.0_wp
    rel_mse = 0.0_wp
    abs_mse = 0.0_wp
    max_ref = 0.0_wp
    max_field = 0.0_wp
    min_ref = 0.0_wp
    min_field = 0.0_wp

    m_local = m2*( i_end - i_start + 1 )
    m_global = global_sum( m_local )

    !$ACC WAIT
    !$ACC PARALLEL LOOP COLLAPSE(2) DEFAULT(PRESENT) &
    !$ACC   PRIVATE(abs_err, rel_err) &
    !$ACC   REDUCTION(MAX: max_rel_err, max_abs_err) &
    !$ACC   REDUCTION(+: is_close_count, rel_mse, abs_mse) ASYNC(1)
    DO i2 = 1, m2
      DO i1 = i_start, i_end

        ! max absolute differences
        abs_err = ABS( field_ref(i1,i2) - field(i1,i2) )
        max_abs_err = MAX( max_abs_err, abs_err )

        ! max relative differences
        IF( field_ref(i1,i2) /= 0.0_wp ) THEN
          rel_err = abs_err/ABS(field_ref(i1,i2))
          max_rel_err = MAX( max_rel_err, rel_err )
        ENDIF

        ! is close check
        is_close = abs_err <= ( atol + rtol * ABS(field_ref(i1,i2)) )
        IF( is_close ) is_close_count = is_close_count + 1

        ! absolute mean squared error
        abs_mse = abs_mse + abs_err**2

        ! relative mean squared error
        rel_mse = rel_mse + field(i1,i2)**2

      ENDDO
    ENDDO
    !$ACC END PARALLEL LOOP

    !$ACC WAIT
    max_abs_err = global_max( max_abs_err )
    max_rel_err = global_max( max_rel_err )

    is_close_count = global_sum( is_close_count )
    abs_mse = global_sum( abs_mse )
    rel_mse = global_sum( rel_mse )

    i_max_abs_err1 = 0
    i_max_abs_err2 = 0
    i_max_rel_err1 = 0
    i_max_rel_err2 = 0

    !$ACC PARALLEL LOOP COLLAPSE(2) DEFAULT(PRESENT) &
    !$ACC   PRIVATE(abs_err, rel_err) &
    !$ACC   COPY(i_max_abs_err1, i_max_abs_err2, i_max_rel_err1, i_max_rel_err2) ASYNC(1)
    DO i2 = 1, m2
      DO i1 = i_start, i_end

        ! max absolute differences
        abs_err = ABS( field_ref(i1,i2) - field(i1,i2) )
        IF ( abs_err == max_abs_err ) THEN
          i_max_abs_err1 = i1
          i_max_abs_err2 = i2
        END IF

        ! max relative differences
        IF( field_ref(i1,i2) /= 0.0_wp ) THEN
          rel_err = abs_err/ABS(field_ref(i1,i2))

          IF ( rel_err == max_rel_err ) THEN
            i_max_rel_err1 = i1
            i_max_rel_err2 = i2
          END IF
        ENDIF

      ENDDO
    ENDDO
    !$ACC END PARALLEL LOOP

    !$ACC WAIT
    i_max_abs_err1 = global_max( i_max_abs_err1 )
    i_max_abs_err2 = global_max( i_max_abs_err2 )
    i_max_rel_err1 = global_max( i_max_rel_err1 )
    i_max_rel_err2 = global_max( i_max_rel_err2 )

    !$ACC PARALLEL LOOP COLLAPSE(2) DEFAULT(PRESENT) &
    !$ACC   REDUCTION(MAX: max_ref, max_field) &
    !$ACC   REDUCTION(MIN: min_ref, min_field) &
    !$ACC   ASYNC(1)
    DO i2 = 1, m2
      DO i1 = i_start, i_end

        ! max values
        max_ref = MAX( max_ref, ABS(field_ref(i1,i2)) )
        max_field = MAX( max_field, ABS(field(i1,i2)) )

        ! min values
        min_ref = MIN( min_ref, ABS(field_ref(i1,i2)) )
        min_field = MIN( min_field, ABS(field(i1,i2)) )

      ENDDO
    ENDDO
    !$ACC END PARALLEL LOOP

    !$ACC WAIT
    max_ref = global_max(max_ref)
    max_field = global_max(max_field)

    min_ref = global_min(min_ref)
    min_field = global_min(min_field)

    IF (is_close_count == m_global) THEN
        is_close_str = 'Yes'
    ELSE
        is_close_str = 'No'
    END IF
    WRITE (message_text, '(A20, 2X, A8, 2X, F8.1, 2X, E12.4, 2X, E12.4, 2X, E12.4, 2X, "(", I5, ",", I4, ")", 2X, E12.4, 2X, "(", I5, ",", I4, ")", 2X, E12.4, 2X, E12.4, 2X, E12.4, 2X, E12.4)' ) &
       field_name, is_close_str, 100_wp*REAL(is_close_count,wp)/m_global, abs_mse/rel_mse, abs_mse/m_global, max_rel_err, i_max_rel_err1, i_max_rel_err2, max_abs_err, i_max_rel_err1,  i_max_rel_err2, max_ref, max_field, min_ref, min_field
    CALL message('', message_text)

  END SUBROUTINE verify_field_wp

  SUBROUTINE print_verify_header(table_name)

    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: table_name

    CALL message('','')

    IF( PRESENT(table_name) ) THEN
      WRITE (message_text, *) &
          '-------------------- ', table_name, ' --------------------'
      CALL message('', message_text)
    END IF

    WRITE (message_text, '(A20, 2X, A8, 2X, A8, 2X, A12, 2X, A12, 2X, A12, 2X, "(", A5, ", ", A3, ")", 2X, A12, 2X, "(", A5, ", ", A3, ")", 2X, A12, 2X, A12, 2X, A12, 2X, A12 )') &
        'field', 'is_close', 'percent', 'rel MSE', 'abs MSE', 'max_rel_err', 'jc/e', 'jk', 'max_abs_err', 'jc/e', 'jk', 'max_abs_ref', 'max_abs_field', 'min_abs_ref', 'min_abs_field'
    CALL message('', message_text)

    WRITE (message_text, '(A20, 2X, A8, 2X, A8, 2X, A12, 2X, A12, 2X, A12, 2X, A12, 2X, A12, 2X, A12, 2X, A12, 2X, A12, 2X, A12, 2X, A12)') &
        '--------------------', '--------', '--------', '------------', '------------', '------------', '------------', '------------', '------------', '------------', '------------', '------------', '------------'
    CALL message('', message_text)

  END SUBROUTINE print_verify_header

  SUBROUTINE print_verify_footer()

    WRITE (message_text, '(A20, 2X, A8, 2X, A8, 2X, A12, 2X, A12, 2X, A12, 2X, A12, 2X, A12, 2X, A12, 2X, A12, 2X, A12, 2X, A12, 2X, A12)') &
        '--------------------', '--------', '--------', '------------', '------------', '------------', '------------', '------------', '------------', '------------', '------------', '------------', '------------'
    CALL message('', message_text)
    CALL message('','')

  END SUBROUTINE print_verify_footer
#endif


END MODULE mo_nh_verify_utils
