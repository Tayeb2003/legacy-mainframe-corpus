! Copyright (C) 2004- DWD, MPI-M, DKRZ, KIT, ETH, MeteoSwiss
! SPDX-License-Identifier: BSD-3-Clause
! Project URL: https://icon-model.org

! Starts and stops ragnarok (and Kokkos) for a model.
#ifndef __NO_RAGNAROK__

MODULE mo_ragnarok_setup

  USE mo_mpi,        ONLY: my_process_is_work, my_process_is_mpi_test, my_process_is_stdio
  USE mo_ragnarok,   ONLY: init_ragnarok, finalize_ragnarok
#ifdef _OPENACC
#ifdef __HIP__
  USE openacc,       ONLY: acc_get_hip_stream, acc_get_device_num, acc_get_device_type, acc_handle_kind
#else
  USE openacc,       ONLY: acc_get_cuda_stream, acc_get_device_num, acc_get_device_type, acc_handle_kind
#endif
#endif

  IMPLICIT NONE

  PRIVATE

  PUBLIC :: init_ragnarok_model
  PUBLIC :: finalize_ragnarok_model

CONTAINS

  !> Call after set_mpi_work_communicators. Runs on the computing ranks only
  !! (work PEs and the p_test_run test PE): I/O ranks stop inside
  !! init_io_processes and would never finalize it.
  SUBROUTINE init_ragnarok_model()
#ifdef _OPENACC
    INTEGER(acc_handle_kind) :: stream
#endif

    IF (.NOT. (my_process_is_work() .OR. my_process_is_mpi_test())) RETURN

#ifdef _OPENACC
#ifdef __HIP__
    stream = acc_get_hip_stream(1)
#else
    stream = acc_get_cuda_stream(1)
#endif
    ! Kokkos must use the GPU already bound to this rank's OpenACC runtime
    CALL init_ragnarok(my_process_is_stdio(), &
      &                device_id=acc_get_device_num(acc_get_device_type()), &
      &                stream_id=stream)
#else
    CALL init_ragnarok(my_process_is_stdio())
#endif
  END SUBROUTINE init_ragnarok_model

  !> Counterpart of init_ragnarok_model, on the same ranks.
  SUBROUTINE finalize_ragnarok_model()
    IF (my_process_is_work() .OR. my_process_is_mpi_test()) CALL finalize_ragnarok()
  END SUBROUTINE finalize_ragnarok_model

END MODULE mo_ragnarok_setup
#endif /* __NO_RAGNAROK__ */
