! -----------------------------------------------------------------------------
! Test of the stress, one part at a time. Not used in production runs.
!
! Method
!   With the orbitals held fixed, each energy term is an explicit function of
!   the cell. For the six strains +h and -h the module calls cell_apply, computes
!   the energy terms again and compares the central difference with stress_part.
!   No SCF is needed, so an error shows up in the term that causes it.
!
! Use: set the environment variable AMDKIIT_STRESS_CHECK (as AMDKIIT_K3_CHECKS).
! Called from: main, after optimize. Returns at once if the variable is not set.
! Plan: doc/plans/CELL_OPT_PLAN.md, section 8.
! -----------------------------------------------------------------------------
MODULE stress_check
  USE kinds, ONLY: dp
  USE cell_opt_types, ONLY: cell_opt_todo
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: stress_run_check

CONTAINS

  SUBROUTINE stress_run_check()
    CHARACTER(LEN=8) :: val
    INTEGER :: stat
    CALL GET_ENVIRONMENT_VARIABLE('AMDKIIT_STRESS_CHECK', val, STATUS=stat)
    IF (stat /= 0) RETURN
    CALL cell_opt_todo('stress_run_check')
  END SUBROUTINE stress_run_check

END MODULE stress_check
