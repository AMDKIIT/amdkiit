! -----------------------------------------------------------------------------
! Test of the stress, one part at a time. Not used in production runs.
!
! Method
!   With the orbitals held fixed, each energy term is an explicit function of
!   the cell. For the six strains the module calls cell_apply at +h and -h and
!   compares the central difference with stress_part. Kinetic, Hartree, Ewald,
!   local and nonlocal use h = 1e-4. XC uses h = 2e-5, because the smaller
!   off-diagonal XC derivative still has a truncation error above 1e-8 at 1e-4,
!   while the local term loses digits in the energy difference at 2e-5.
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
    USE cell_opt_types, ONLY: want_stress
    USE ions_types, ONLY: any_nlcc, atom_t
    USE parallel_env, ONLY: ionode
    USE stress_gspace, ONLY: stress_kinetic, stress_hartree, stress_ewald, stress_local
    USE stress_nonlocal, ONLY: stress_nl_gamma, stress_nl_k
    USE electronic_state, ONLY: hfx_scale
    USE stress_hfx, ONLY: stress_exchange
    USE stress_xc, ONLY: stress_xc_semilocal, stress_nlcc
    CHARACTER(LEN=32) :: val
    INTEGER :: stat, ic, ia, ib, ip, npart
    REAL(KIND=dp) :: a0(3, 3), a1(3, 3), frac(3, atom_t), eps(3, 3)
    REAL(KIND=dp) :: st(3, 3, 7), fd, ana, err, scale, stnl(3, 3)
    REAL(KIND=dp) :: eplus(7), eminus(7), eplus_xc(7), eminus_xc(7)
    REAL(KIND=dp), PARAMETER :: h = 1.0e-4_dp, h_xc = 2.0e-5_dp
    REAL(KIND=dp), PARAMETER :: atol = 1.0e-8_dp, rtol = 1.0e-6_dp
    CHARACTER(LEN=12), PARAMETER :: name(7) = [ CHARACTER(LEN=12) :: &
         'kinetic', 'Hartree', 'Ewald', 'local PP', 'nonlocal PP', 'XC', 'exact exch.' ]
    ! Six symmetric strains: 11, 22, 33, 23, 13, 12.
    INTEGER, PARAMETER :: pair_a(6) = [1, 2, 3, 2, 1, 1]
    INTEGER, PARAMETER :: pair_b(6) = [1, 2, 3, 3, 3, 2]
    LOGICAL :: failed

    CALL GET_ENVIRONMENT_VARIABLE('AMDKIIT_STRESS_CHECK', val, STATUS=stat)
    IF (stat /= 0) RETURN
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
    want_stress = .TRUE.
    CALL cell_energy_refresh()
    want_stress = .FALSE.
    IF (gamma_point) THEN
      CALL stress_nl_gamma(st(:, :, 5))
    ELSE
      CALL stress_nl_k(st(:, :, 5))
    END IF
    CALL stress_xc_semilocal(st(:, :, 6))
    IF (any_nlcc) THEN
      CALL stress_nlcc(stnl)
      st(:, :, 6) = st(:, :, 6) + stnl
    END IF
    npart = 6
    IF (hfx_scale > 0.0_dp) THEN
      CALL stress_exchange(st(:, :, 7))
      npart = 7
    END IF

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

      eps = 0.0_dp
      eps(ia, ib) = h_xc
      IF (ia /= ib) eps(ib, ia) = h_xc
      CALL strained_cell(a0, eps, a1)
      CALL cell_apply(a1, frac)
      CALL part_energies(eplus_xc)

      eps = -eps
      CALL strained_cell(a0, eps, a1)
      CALL cell_apply(a1, frac)
      CALL part_energies(eminus_xc)

      DO ip = 1, npart
        IF (ip == 6) THEN
          fd = (eplus_xc(ip) - eminus_xc(ip)) / (2.0_dp * h_xc)
        ELSE
          fd = (eplus(ip) - eminus(ip)) / (2.0_dp * h)
        END IF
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
    USE cell_types, ONLY: cell_volume, gamma_point
    USE density, ONLY: eval_density, rhor2g
    USE density_k, ONLY: eval_density_k
    USE electronic_state, ONLY: eh, ehfx, eke, enl, eloc, esr, exc, hfx_scale, nstate
    USE hfx_k, ONLY: e_hfx_k
    USE kpoint_types, ONLY: ngkx_l, nkpt
    USE potential, ONLY: eval_pot
    USE pseudopotential, ONLY: pp_energy
    USE total_energy, ONLY: e_hartree, e_hfx, e_ke, e_sr, e_xc
    USE total_energy_k, ONLY: e_ke_k, pp_energy_k
    USE xc, ONLY: cal_vpot_ex
    REAL(KIND=dp), INTENT(OUT) :: e(7)
    COMPLEX(KIND=dp), ALLOCATABLE :: hx(:, :, :)
    IF (gamma_point) THEN
      CALL eval_density()
    ELSE
      CALL eval_density_k()
    END IF
    CALL rhor2g()
    IF (gamma_point) THEN
      CALL e_ke()
    ELSE
      CALL e_ke_k()
    END IF
    CALL e_hartree()
    CALL e_sr()
    IF (gamma_point) THEN
      CALL pp_energy()
    ELSE
      CALL pp_energy_k()
    END IF
    CALL eval_pot()
    CALL cal_vpot_ex()
    CALL e_xc()
    e(1) = eke
    e(2) = REAL(eh, dp) * cell_volume
    e(3) = esr
    e(4) = REAL(eloc, dp)
    e(5) = enl
    e(6) = exc
    e(7) = 0.0_dp
    IF (hfx_scale > 0.0_dp) THEN
      IF (gamma_point) THEN
        CALL e_hfx()
      ELSE
        ALLOCATE(hx(ngkx_l, nstate, nkpt))
        CALL e_hfx_k(hx)
        DEALLOCATE(hx)
      END IF
      e(7) = ehfx
    END IF
  END SUBROUTINE part_energies

END MODULE stress_check
