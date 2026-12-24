!------------------------------------------------------------------------------
! timers_test: unit test of module timers (src/core/timers.f90).
! Checks nesting, self time = inclusive time - time of the children, call
! counts, the level switch, recursion, that a mismatched stop is repaired and
! counted, and that the call tree separates the callers of a timer. Build and run (after building amdkiit):
!   mpifort -I build/mod tools/timers_test.f90 build/src/libamdkiit.a ... 
! or simply, from the build directory:
!   see tools/run_timers_test.sh
! Prints ALL TESTS PASSED on success.
!------------------------------------------------------------------------------
PROGRAM timers_test
  USE timers
  IMPLICIT NONE
  INTEGER(tm_i8) :: calls
  REAL(KIND=dp) :: incl, self, mx, incl_child, self_child
  INTEGER :: nfail, n1, n2
  REAL(KIND=dp) :: t0, t1

  nfail = 0
  CALL timers_init()
  CALL tm_set_level(2)

  ! outer 0.20 s, inner 0.10 s, twice
  CALL tm_start(TM_TOTAL)
  CALL spin(0.05_dp)
  CALL tm_start(TM_INIT)
  CALL spin(0.10_dp)
  CALL tm_stop(TM_INIT)
  CALL spin(0.05_dp)
  CALL tm_stop(TM_TOTAL)
  CALL tm_start(TM_TOTAL)
  CALL tm_start(TM_INIT)
  CALL spin(0.10_dp)
  CALL tm_stop(TM_INIT)
  CALL tm_stop(TM_TOTAL)

  CALL tm_get(TM_TOTAL, calls, incl, self, mx)
  CALL tm_get(TM_INIT, calls, incl_child, self_child, mx)
  CALL check(calls == 2_tm_i8, 'child call count', nfail)
  CALL check(ABS(incl_child - 0.20_dp) < 0.05_dp, 'child inclusive time in seconds', nfail)
  CALL check(ABS(self_child - incl_child) < 1.0E-6_dp, 'leaf self = inclusive', nfail)
  CALL tm_get(TM_TOTAL, calls, incl, self, mx)
  CALL check(calls == 2_tm_i8, 'parent call count', nfail)
  CALL check(ABS((incl - self) - incl_child) < 1.0E-3_dp, 'parent self = inclusive - children', nfail)
  CALL check(incl >= 0.30_dp - 0.05_dp, 'parent inclusive time', nfail)
  CALL check(mx > 0.0_dp .AND. mx <= incl, 'max single call', nfail)

  ! level switch: a level-2 timer is not recorded at level 1
  CALL tm_set_level(1)
  CALL tm_start(TM_FFT)
  CALL spin(0.01_dp)
  CALL tm_stop(TM_FFT)
  CALL tm_get(TM_FFT, calls, incl, self, mx)
  CALL check(calls == 0_tm_i8, 'level 2 timer inactive at level 1', nfail)

  ! level 0: nothing is recorded
  CALL tm_set_level(0)
  CALL tm_start(TM_E_TOTAL)
  CALL tm_stop(TM_E_TOTAL)
  CALL tm_get(TM_E_TOTAL, calls, incl, self, mx)
  CALL check(calls == 0_tm_i8, 'level 0 records nothing', nfail)
  CALL tm_set_level(2)

  ! recursion: timed once, at the outermost call
  CALL tm_start(TM_EVAL_POT)
  CALL tm_start(TM_EVAL_POT)
  CALL spin(0.01_dp)
  CALL tm_stop(TM_EVAL_POT)
  CALL tm_stop(TM_EVAL_POT)
  CALL tm_get(TM_EVAL_POT, calls, incl, self, mx)
  CALL check(calls == 1_tm_i8, 'recursive call counted once', nfail)

  ! a stop that does not match the innermost timer is repaired, not fatal
  CALL tm_start(TM_PCG)
  CALL tm_start(TM_PRECON)
  CALL tm_stop(TM_PCG)
  CALL check(tm_n_unbalanced() == 1, 'mismatch counted', nfail)
  CALL tm_get(TM_PRECON, calls, incl, self, mx)
  CALL check(calls == 1_tm_i8, 'inner timer closed by repair', nfail)

  ! a stop without a start is ignored
  CALL tm_stop(TM_FORCES)
  CALL tm_get(TM_FORCES, calls, incl, self, mx)
  CALL check(calls == 0_tm_i8, 'stop without start ignored', nfail)

  ! call tree: the same timer under two callers gives two nodes
  CALL timers_init()
  CALL tm_start(TM_TOTAL)
  CALL tm_start(TM_INIT)
  CALL tm_start(TM_APPLY_H)
  CALL spin(0.02_dp)
  CALL tm_stop(TM_APPLY_H)
  CALL tm_stop(TM_INIT)
  CALL tm_start(TM_MD)
  CALL tm_start(TM_APPLY_H)
  CALL spin(0.05_dp)
  CALL tm_stop(TM_APPLY_H)
  CALL tm_start(TM_APPLY_H)
  CALL tm_stop(TM_APPLY_H)
  CALL tm_stop(TM_MD)
  CALL tm_stop(TM_TOTAL)
  n1 = tm_node_child(0, TM_TOTAL, .FALSE.)
  n2 = tm_node_child(tm_node_child(n1, TM_MD, .FALSE.), TM_APPLY_H, .FALSE.)
  n1 = tm_node_child(tm_node_child(n1, TM_INIT, .FALSE.), TM_APPLY_H, .FALSE.)
  CALL check(n1 > 0 .AND. n2 > 0 .AND. n1 /= n2, 'one node per caller', nfail)
  CALL tm_node_get(n1, calls, incl_child, self)
  CALL check(calls == 1_tm_i8, 'calls from the first caller', nfail)
  CALL tm_node_get(n2, calls, self_child, self)
  CALL check(calls == 2_tm_i8, 'calls from the second caller', nfail)
  CALL tm_get(TM_APPLY_H, calls, incl, self, mx)
  CALL check(calls == 3_tm_i8, 'calls from all callers', nfail)
  CALL check(ABS(incl - incl_child - self_child) < 1.0E-6_dp, 'sum over callers = total', nfail)
  CALL check(tm_node_child(n1, TM_FFT, .FALSE.) == 0, 'missing node is 0', nfail)

  IF (nfail == 0) THEN
    WRITE(*,'(A)') 'ALL TESTS PASSED'
  ELSE
    WRITE(*,'(A,I0)') 'TESTS FAILED: ', nfail
    STOP 1
  END IF

CONTAINS

  SUBROUTINE spin(seconds)
    REAL(KIND=dp), INTENT(IN) :: seconds
    CALL CPU_TIME(t0)
    ! busy wait on the wall clock, so the test does not depend on CPU speed
    BLOCK
      INTEGER(tm_i8) :: c0, c1, rate
      CALL SYSTEM_CLOCK(c0, rate)
      DO
        CALL SYSTEM_CLOCK(c1)
        IF (REAL(c1 - c0, KIND=dp) / REAL(rate, KIND=dp) >= seconds) EXIT
      END DO
    END BLOCK
    CALL CPU_TIME(t1)
  END SUBROUTINE spin

  SUBROUTINE check(ok, what, nfail)
    LOGICAL, INTENT(IN) :: ok
    CHARACTER(LEN=*), INTENT(IN) :: what
    INTEGER, INTENT(INOUT) :: nfail
    IF (.NOT. ok) THEN
      WRITE(*,'(2A)') 'FAILED: ', what
      nfail = nfail + 1
    END IF
  END SUBROUTINE check

END PROGRAM timers_test
