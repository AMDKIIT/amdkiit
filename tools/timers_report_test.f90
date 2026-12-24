!------------------------------------------------------------------------------
! timers_report_test: the ranks enter different sections, in a different order;
! tm_report must merge their call trees (no deadlock, correct averages).
! Run with 2 or more ranks by tools/run_timers_test.sh, which checks the report
! with tools/timing_check.py.
!------------------------------------------------------------------------------
PROGRAM timers_report_test
  USE timers
  USE timers_report, ONLY: tm_report
  USE mympi
  USE parallel_env, ONLY: ncpu, icpu, global_ncpu, global_icpu, ionode
  IMPLICIT NONE
  CALL MPI_Start
  CALL MPI_get_ncpu(ncpu)
  CALL MPI_get_cpuid(icpu)
  global_ncpu = ncpu
  global_icpu = icpu
  ionode = (icpu == 1)
  CALL timers_init()
  CALL tm_set_level(2)
  CALL tm_start(TM_TOTAL)
  IF (MOD(icpu, 2) == 1) THEN          ! ranks 1, 3, ...
    CALL work(TM_INIT, TM_APPLY_H, 0.04)
    CALL work(TM_MD, TM_FFT, 0.04)
  ELSE                                 ! ranks 2, 4, ...: other order, other sections
    CALL work(TM_MD, TM_APPLY_H, 0.02)
    CALL work(TM_INIT, TM_APPLY_H, 0.02)
    CALL work(TM_BANDS, TM_EVAL_POT, 0.04)
  END IF
  CALL tm_report('timers_report_test.csv')
  CALL mpi_stop
CONTAINS
  SUBROUTINE work(outer, inner, seconds)
    INTEGER, INTENT(IN) :: outer, inner
    REAL, INTENT(IN) :: seconds
    REAL(KIND=dp) :: t0
    CALL tm_start(outer)
    CALL tm_start(inner)
    t0 = tm_wtime()
    DO WHILE (tm_wtime() - t0 < seconds)
    END DO
    CALL tm_stop(inner)
    CALL tm_stop(outer)
  END SUBROUTINE work
END PROGRAM timers_report_test
