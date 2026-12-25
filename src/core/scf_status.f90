! Purpose: record how an SCF cycle ended and warn if it is not converged.
!
! Every SCF routine calls scf_report once when it leaves its loop. The flag
! scf_converged (run_control) is then valid for both solvers, and the geometry
! optimizer uses it so that it never calls a geometry converged on the forces
! of an unconverged SCF.
MODULE scf_status
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: scf_report

CONTAINS

  ! Arguments: converged - the SCF met its criterion.
  !            nstep     - number of SCF steps done.
  SUBROUTINE scf_report(converged, nstep)
    USE parallel_env, ONLY: ionode
    USE run_control, ONLY: dav, scf_converged, TASK_OPTION
    LOGICAL, INTENT(IN) :: converged
    INTEGER, INTENT(IN) :: nstep

    scf_converged = converged
    IF (converged .OR. .NOT. ionode) RETURN
    WRITE(6, '(A,I0,A)') ' WARNING: SCF NOT CONVERGED after ', nstep, &
         ' steps. Increase '//TRIM(MERGE('SCF_MAX  ', 'MAX_STEPS', dav%solver == 'davidson'))//'.'
    IF (TASK_OPTION == 'GEOMETRY_OPTIMIZATION' .OR. TASK_OPTION == 'MOLECULAR_DYNAMICS') &
         WRITE(6, '(A)') '          The forces of this step are not accurate.'
  END SUBROUTINE scf_report

END MODULE scf_status
