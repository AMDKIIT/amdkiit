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
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: stress_run_check

CONTAINS

  SUBROUTINE stress_run_check()
    USE cell_types, ONLY: a_cell, gamma_point
    USE cell_update, ONLY: cell_apply, cell_energy_refresh, cell_frac_from_atco, radial_tables_rebuild
    USE ions_types, ONLY: atom_t
    USE parallel_env, ONLY: ionode
    USE stress_gspace, ONLY: stress_kinetic, stress_hartree, stress_ewald, stress_local
    USE stress_nonlocal, ONLY: stress_nl_gamma
    CHARACTER(LEN=32) :: val
    INTEGER :: stat, ic, ia, ib, ip
    REAL(KIND=dp) :: a0(3, 3), a1(3, 3), frac(3, atom_t), eps(3, 3)
    REAL(KIND=dp) :: st(3, 3, 5), fd, ana, err, scale, eplus(5), eminus(5)
    REAL(KIND=dp), PARAMETER :: h = 1.0e-4_dp
    REAL(KIND=dp), PARAMETER :: atol = 1.0e-8_dp, rtol = 1.0e-6_dp
    CHARACTER(LEN=12), PARAMETER :: name(5) = [ CHARACTER(LEN=12) :: &
         'kinetic', 'Hartree', 'Ewald', 'local PP', 'nonlocal PP' ]
    ! Six symmetric strains: 11, 22, 33, 23, 13, 12.
    INTEGER, PARAMETER :: pair_a(6) = [1, 2, 3, 2, 1, 1]
    INTEGER, PARAMETER :: pair_b(6) = [1, 2, 3, 3, 3, 2]
    LOGICAL :: failed

    CALL GET_ENVIRONMENT_VARIABLE('AMDKIIT_STRESS_CHECK', val, STATUS=stat)
    IF (stat /= 0) RETURN
    IF (.NOT. gamma_point) THEN
      IF (ionode) WRITE(6, '(A)') 'STRESS_CHECK: k points are stage 3, skipped'
      RETURN
    END IF

    ! Same radial tables the strained energies will use.
    CALL radial_tables_rebuild()
    CALL cell_frac_from_atco(frac)
    a0 = a_cell
    CALL cell_apply(a0, frac)
    CALL cell_energy_refresh()

    CALL stress_kinetic(st(:, :, 1))
    CALL stress_hartree(st(:, :, 2))
    CALL stress_ewald(st(:, :, 3))
    CALL stress_local(st(:, :, 4))
    CALL stress_nl_gamma(st(:, :, 5))

    failed = .FALSE.
    DO ic = 1, 6
      ia = pair_a(ic)
      ib = pair_b(ic)
      eps = 0.0_dp
      eps(ia, ib) = h
      IF (ia /= ib) eps(ib, ia) = h
      CALL strained_cell(a0, eps, a1)
      CALL cell_apply(a1, frac)
      CALL part_energies(eplus)

      eps = -eps
      CALL strained_cell(a0, eps, a1)
      CALL cell_apply(a1, frac)
      CALL part_energies(eminus)

      DO ip = 1, 5
        fd = (eplus(ip) - eminus(ip)) / (2.0_dp * h)
        IF (ia == ib) THEN
          ana = st(ia, ib, ip)
        ELSE
          ! A symmetric shear changes both eps(a,b) and eps(b,a).
          ana = st(ia, ib, ip) + st(ib, ia, ip)
        END IF
        err = ABS(ana - fd)
        scale = MAX(ABS(ana), ABS(fd))
        IF (ionode) WRITE(6, '(A,I1,I1,1X,A,2ES16.8,A,ES12.4)') &
             'STRESS_CHECK ', ia, ib, name(ip), ana, fd, ' err ', err
        IF (err > atol .AND. err > rtol * scale) THEN
          failed = .TRUE.
          IF (ionode) WRITE(6, '(A,I1,I1,1X,A)') 'STRESS_CHECK FAIL ', ia, ib, name(ip)
        END IF
      END DO
    END DO

    CALL cell_apply(a0, frac)
    CALL cell_energy_refresh()
    IF (failed) THEN
      IF (ionode) WRITE(6, '(A)') 'STRESS_CHECK FAIL'
      STOP
    END IF
    IF (ionode) WRITE(6, '(A)') 'STRESS_CHECK PASS'
  END SUBROUTINE stress_run_check

  SUBROUTINE strained_cell(a0, eps, a1)
    REAL(KIND=dp), INTENT(IN) :: a0(3, 3), eps(3, 3)
    REAL(KIND=dp), INTENT(OUT) :: a1(3, 3)
    INTEGER :: i, j, k
    ! Columns of a_cell are the lattice vectors. r' = (1+eps) r.
    a1 = a0
    DO j = 1, 3
      DO i = 1, 3
        DO k = 1, 3
          a1(i, j) = a1(i, j) + eps(i, k) * a0(k, j)
        END DO
      END DO
    END DO
  END SUBROUTINE strained_cell

  SUBROUTINE part_energies(e)
    USE cell_types, ONLY: cell_volume
    USE density, ONLY: eval_density, rhor2g
    USE electronic_state, ONLY: eh, eke, enl, eloc, esr
    USE pseudopotential, ONLY: pp_energy
    USE total_energy, ONLY: e_hartree, e_ke, e_sr
    REAL(KIND=dp), INTENT(OUT) :: e(5)
    CALL eval_density()
    CALL rhor2g()
    CALL e_ke()
    CALL e_hartree()
    CALL e_sr()
    CALL pp_energy()
    e(1) = eke
    e(2) = REAL(eh, dp) * cell_volume
    e(3) = esr
    e(4) = REAL(eloc, dp)
    e(5) = enl
  END SUBROUTINE part_energies

END MODULE stress_check
