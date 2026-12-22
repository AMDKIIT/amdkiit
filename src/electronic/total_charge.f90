! -----------------------------------------------------------------------------
! Optional total charge. Absent CHARGE, or CHARGE 0, leaves the neutral
! electron count and occupations from setbasis unchanged.
! -----------------------------------------------------------------------------
MODULE total_charge_mod
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: apply_total_charge

CONTAINS

  SUBROUTINE apply_total_charge()
  ! Purpose: set the electron count and occupations for a charged cell, and
  !   stop a neutral closed-shell run with an odd number of electrons.
  ! Equation: N_el = N_neutral - CHARGE, with CHARGE in units of e.
  !   Charge -1 adds one electron. Closed shell requires an even N_el and
  !   occupation 2. Open shell uses occupation 1 and NSTATE = N_el.
  !   The periodic G = 0 electrostatic term stays omitted, which is the
  !   uniform neutralizing background. The unused charged-system self term
  !   is left at zero.
  ! Arguments: none. Reads total_charge, tn_velec, open_shell.
  !   Updates tn_velec, nstate, and occ when CHARGE is not zero.
  ! Parallelisation: every rank applies the same integer count.
  ! Spec section: input parsing; neutral Gamma path is unchanged.
    USE parallel_env, ONLY: ionode
    USE run_control, ONLY: total_charge
    USE electronic_state, ONLY: charge, open_shell, nstate, occ, tn_velec
    IMPLICIT NONE
    INTEGER :: nel, i
    REAL(dp) :: rounded

    IF (total_charge == 0.0_dp) THEN
      IF (.NOT. open_shell .AND. MOD(tn_velec, 2) /= 0) THEN
        IF (ionode) WRITE(6, '(A,I0)') &
             'ERROR: odd number of valence electrons; set OPEN_SHELL. N_el = ', tn_velec
        STOP 1
      END IF
      RETURN
    END IF

    rounded = ANINT(total_charge)
    IF (ABS(total_charge - rounded) > 1.0e-8_dp) THEN
      IF (ionode) WRITE(6, '(A)') 'CHARGE must be an integer number of electrons'
      STOP
    END IF

    nel = tn_velec - NINT(rounded)
    IF (nel <= 0) THEN
      IF (ionode) WRITE(6, '(A,I0)') 'CHARGE leaves no electrons: ', nel
      STOP
    END IF

    ! Keep the documented charged-system self correction inactive.
    charge = 0.0_dp
    tn_velec = nel

    IF (ALLOCATED_OCC()) DEALLOCATE(occ)

    IF (open_shell) THEN
      nstate = nel
      ALLOCATE(occ(nstate))
      DO i = 1, nstate
        occ(i) = 1.0_dp
      END DO
    ELSE
      IF (MOD(nel, 2) /= 0) THEN
        IF (ionode) WRITE(6, '(A,I0)') &
             'CHARGE gives an odd electron count; set OPEN_SHELL. N_el = ', nel
        STOP
      END IF
      nstate = nel / 2
      ALLOCATE(occ(nstate))
      DO i = 1, nstate
        occ(i) = 2.0_dp
      END DO
    END IF

    IF (ionode) THEN
      WRITE(6, '(A,F8.2)') 'CHARGE = ', total_charge
      WRITE(6, '(A,I0)') 'Charged valence electrons = ', tn_velec
    END IF

  CONTAINS

    LOGICAL FUNCTION ALLOCATED_OCC()
      ALLOCATED_OCC = ASSOCIATED(occ)
    END FUNCTION ALLOCATED_OCC

  END SUBROUTINE apply_total_charge

END MODULE total_charge_mod
