! -----------------------------------------------------------------------------
! Change of the simulation cell during a run.
!
! Purpose
!   Bring every quantity that depends on the lattice up to date after the
!   lattice vectors moved. No other module changes a_cell.
!
! Two kinds of update
!   cell_apply          Small step. The Miller indices (inyh) of the plane waves
!                       and the FFT mesh stay. Orbital coefficients stay valid and
!                       orthonormal, and the stress is the exact derivative of
!                       the energy.
!   cell_basis_rebuild  New set of plane waves for the present cell at the input
!                       cutoff. Done when a cell optimization has converged.
!
! Unit of length in reciprocal space
!   a_lattice, twopibya, twopibya2 and Gcutoff keep their values from the start
!   of the run. They are only a unit here, not the length of a_1. The radial
!   tables of the pseudopotentials are functions of |G|**2 and stay valid.
!
! Called from: cell_opt (opt), stress_check (stress), restart_cell (io).
! Plan: doc/plans/CELL_OPT_PLAN.md, sections 3 and 4.
! -----------------------------------------------------------------------------
MODULE cell_update
  USE kinds, ONLY: dp
  USE cell_opt_types, ONLY: cell_opt_todo, cell_opt, cell_enable_table_margin
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: cell_apply, cell_basis_rebuild, cell_basis_is_valid
  PUBLIC :: cell_frac_from_atco, cell_energy_refresh, radial_tables_rebuild
  PUBLIC :: cell_apply_run_check

  LOGICAL, SAVE :: tables_ready_for_margin = .FALSE.

CONTAINS

  ! Fractional coordinates of the present atoms, species-major, shape (3, atom_t).
  SUBROUTINE cell_frac_from_atco(frac)
    USE ions_types, ONLY: atco, atom_p_sp, atom_t, sp_t
    USE cell_types, ONLY: a_cell
    REAL(KIND=dp), INTENT(OUT) :: frac(3, atom_t)
    INTEGER :: is, ia, iat

    iat = 0
    DO is = 1, sp_t
      DO ia = 1, atom_p_sp(is)
        iat = iat + 1
        CALL cart_to_frac(a_cell, atco(1:3, ia, is), frac(:, iat))
      END DO
    END DO
  END SUBROUTINE cell_frac_from_atco

  SUBROUTINE cart_to_frac(a, r, f)
    REAL(KIND=dp), INTENT(IN) :: a(3, 3), r(3)
    REAL(KIND=dp), INTENT(OUT) :: f(3)
    REAL(KIND=dp) :: det, inv(3, 3)

    det = a(1, 1) * (a(2, 2) * a(3, 3) - a(2, 3) * a(3, 2)) &
         - a(1, 2) * (a(2, 1) * a(3, 3) - a(2, 3) * a(3, 1)) &
         + a(1, 3) * (a(2, 1) * a(3, 2) - a(2, 2) * a(3, 1))
    inv(1, 1) = (a(2, 2) * a(3, 3) - a(2, 3) * a(3, 2)) / det
    inv(1, 2) = (a(1, 3) * a(3, 2) - a(1, 2) * a(3, 3)) / det
    inv(1, 3) = (a(1, 2) * a(2, 3) - a(1, 3) * a(2, 2)) / det
    inv(2, 1) = (a(2, 3) * a(3, 1) - a(2, 1) * a(3, 3)) / det
    inv(2, 2) = (a(1, 1) * a(3, 3) - a(1, 3) * a(3, 1)) / det
    inv(2, 3) = (a(1, 3) * a(2, 1) - a(1, 1) * a(2, 3)) / det
    inv(3, 1) = (a(2, 1) * a(3, 2) - a(2, 2) * a(3, 1)) / det
    inv(3, 2) = (a(1, 2) * a(3, 1) - a(1, 1) * a(3, 2)) / det
    inv(3, 3) = (a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)) / det
    f = MATMUL(inv, r)
  END SUBROUTINE cart_to_frac

  ! Rebuild the radial tables so they reach basis_margin * cutoff.
  ! Safe to call more than once. Existing tasks never call it, so their
  ! tables stay at the historical length.
  SUBROUTINE radial_tables_rebuild()
    USE ions_types, ONLY: l_upf, sp_t, any_nlcc
    USE pseudopotential, ONLY: nlppgrid, upf_nlppgrid
    USE exp_igr, ONLY: form_factor, form_factor_upf
    USE nlcc, ONLY: nlcc_form_factor
    INTEGER :: is

    CALL cell_enable_table_margin()
    DO is = 1, sp_t
      IF (l_upf) THEN
        CALL upf_nlppgrid(is)
      ELSE
        CALL nlppgrid(is)
      END IF
    END DO
    IF (l_upf) THEN
      CALL form_factor_upf()
    ELSE
      CALL form_factor()
    END IF
    IF (any_nlcc) CALL nlcc_form_factor()
    tables_ready_for_margin = .TRUE.
  END SUBROUTINE radial_tables_rebuild

  !==========================================================================
  ! cell_apply
  !--------------------------------------------------------------------------
  ! Purpose: set new lattice vectors and atoms, same plane-wave indices.
  !==========================================================================
  SUBROUTINE cell_apply(a_new, frac)
    USE cell_types, ONLY: a_cell, a_lattice, b_cell, cell_volume, gamma_point, &
         gvec, ngpw_l
    USE ions_types, ONLY: atco, atom_p_sp, atom_t, l_upf, sp_t, any_nlcc
    USE set_cell, ONLY: get_cell_volume, set_b_cell
    USE gvectors, ONLY: compute_gvec_gvec2
    USE exp_igr, ONLY: exp_igrxfactor, form_factor, form_factor_upf
    USE nlcc, ONLY: nlcc_form_factor
    USE pseudopotential, ONLY: nlpro, upf_nlpro
    USE pseudopotential_k, ONLY: build_twnl_k
    USE total_energy_k, ONLY: k_ewald_shells
    USE total_energy, ONLY: hfx_kernel_reset
    USE hfx_k, ONLY: hfx_kernel_reset_k
    USE ace_module, ONLY: ace_valid
    USE ace_k, ONLY: ace_k_valid
    USE kpoint_types, ONLY: hgk, igk, ngk_l, nkpt, xk, xkf, xk_full, nk_full
    USE kpoints, ONLY: kpt_cart_to_crystal
    USE timers, ONLY: tm_start, tm_stop, TM_CELL_UPDATE
    REAL(KIND=dp), INTENT(IN) :: a_new(3, 3), frac(:, :)
    INTEGER :: is, ia, iat, ik, m, slot
    REAL(KIND=dp) :: kf(3), g(3), q(3)
    REAL(KIND=dp) :: b_old(3, 3)

    CALL tm_start(TM_CELL_UPDATE)
    IF (.NOT. tables_ready_for_margin) CALL radial_tables_rebuild()

    IF (SIZE(frac, 2) < atom_t) THEN
      WRITE(6, '(A)') 'cell_apply: frac has fewer columns than atoms'
      STOP
    END IF

    b_old = b_cell
    a_cell = a_new
    cell_volume = get_cell_volume(a_cell)
    CALL set_b_cell(a_lattice, a_cell, b_cell)

    iat = 0
    DO is = 1, sp_t
      DO ia = 1, atom_p_sp(is)
        iat = iat + 1
        atco(1:3, ia, is) = MATMUL(a_cell, frac(1:3, iat))
      END DO
    END DO

    CALL compute_gvec_gvec2()

    IF (.NOT. gamma_point) THEN
      DO ik = 1, nkpt
        xk(:, ik) = MATMUL(b_cell, xkf(:, ik))
      END DO
      IF (ALLOCATED(xk_full)) THEN
        DO ik = 1, nk_full
          CALL kpt_cart_to_crystal(b_old, xk_full(:, ik), kf)
          xk_full(:, ik) = MATMUL(b_cell, kf)
        END DO
      END IF
      DO ik = 1, nkpt
        DO m = 1, ngk_l(ik)
          slot = igk(m, ik)
          IF (slot <= ngpw_l) THEN
            g = gvec(:, slot)
          ELSE
            g = -gvec(:, slot - ngpw_l)
          END IF
          q = xk(:, ik) + g
          hgk(m, ik) = DOT_PRODUCT(q, q)
        END DO
      END DO
    END IF

    ! Form factors interpolate the radial tables. Stop here, before that,
    ! when a fixed plane wave has moved past the table.
    IF (.NOT. cell_basis_is_valid()) THEN
      WRITE(6, '(A)') &
           'Cell optimization: the cell left the plane-wave margin. Basis rebuild is not implemented yet'
      STOP
    END IF

    IF (l_upf) THEN
      CALL form_factor_upf()
    ELSE
      CALL form_factor()
    END IF
    IF (any_nlcc) CALL nlcc_form_factor()
    CALL exp_igrxfactor()
    CALL k_ewald_shells()
    IF (l_upf) THEN
      CALL upf_nlpro()
    ELSE
      CALL nlpro()
    END IF
    IF (.NOT. gamma_point) CALL build_twnl_k()

    CALL hfx_kernel_reset()
    CALL hfx_kernel_reset_k()
    ace_valid = .FALSE.
    ace_k_valid = .FALSE.
    CALL tm_stop(TM_CELL_UPDATE)
  END SUBROUTINE cell_apply

  ! Recompute density, potential and energy from the present orbitals.
  SUBROUTINE cell_energy_refresh()
    USE cell_types, ONLY: gamma_point
    USE electronic_state, ONLY: hfx_scale, nstate
    USE density, ONLY: eval_density, rhor2g
    USE density_k, ONLY: eval_density_k
    USE potential, ONLY: eval_pot
    USE xc, ONLY: cal_vpot_ex
    USE pseudopotential, ONLY: pp_energy
    USE total_energy, ONLY: e_total
    USE total_energy_k, ONLY: pp_energy_k, e_total_k
    USE hfx_k, ONLY: e_hfx_k
    USE kpoint_types, ONLY: ngkx_l, nkpt
    COMPLEX(KIND=dp), ALLOCATABLE :: hx(:, :, :)

    IF (gamma_point) THEN
      CALL eval_density()
      CALL rhor2g()
      CALL eval_pot()
      CALL cal_vpot_ex()
      CALL pp_energy()
      CALL e_total()
    ELSE
      CALL eval_density_k()
      CALL rhor2g()
      CALL eval_pot()
      CALL cal_vpot_ex()
      CALL pp_energy_k()
      IF (hfx_scale > 0.0_dp) THEN
        ALLOCATE(hx(ngkx_l, nstate, nkpt))
        CALL e_hfx_k(hx)
        DEALLOCATE(hx)
      END IF
      CALL e_total_k()
    END IF
  END SUBROUTINE cell_energy_refresh

  ! Stage 1 test. Returns at once unless AMDKIIT_CELL_APPLY_CHECK is set.
  ! Identity apply, a small strain, and the inverse strain. The energy of
  ! the strained cell is written so a second run with the same Miller
  ! indices can be compared by tools/cell_apply_check.py.
  SUBROUTINE cell_apply_run_check()
    USE cell_types, ONLY: a_cell, inyh, ngrho_l, gamma_point
    USE electronic_state, ONLY: etotal
    USE ions_types, ONLY: atom_t
    USE parallel_env, ONLY: ionode, icpu
    USE mympi, ONLY: MPI_GlobSumR2s
    CHARACTER(LEN=32) :: val
    INTEGER :: stat, ig
    REAL(KIND=dp) :: a0(3, 3), a1(3, 3), frac(3, atom_t)
    REAL(KIND=dp) :: e0, e1, e2, err
    REAL(KIND=dp), PARAMETER :: h = 1.0e-3_dp

    CALL GET_ENVIRONMENT_VARIABLE('AMDKIIT_CELL_APPLY_CHECK', val, STATUS=stat)
    IF (stat /= 0) RETURN

    ! Energy of the present orbitals, before any table or cell change.
    CALL cell_energy_refresh()
    e0 = etotal
    IF (ionode) WRITE(6, '(A,ES24.16)') 'CELL_APPLY refresh E=', e0

    CALL radial_tables_rebuild()
    CALL cell_frac_from_atco(frac)
    a0 = a_cell
    CALL cell_apply(a0, frac)
    CALL cell_energy_refresh()
    err = ABS(etotal - e0)
    IF (ionode) WRITE(6, '(A,ES24.16)') 'CELL_APPLY margin dE=', err

    CALL cell_apply(a0, frac)
    CALL cell_energy_refresh()
    e0 = etotal

    CALL cell_apply(a0, frac)
    CALL cell_energy_refresh()
    err = ABS(etotal - e0)
    IF (ionode) WRITE(6, '(A,ES24.16)') 'CELL_APPLY identity dE=', err
    IF (err > 1.0e-10_dp) THEN
      IF (ionode) WRITE(6, '(A)') 'CELL_APPLY_CHECK FAIL identity'
      STOP
    END IF

    a1 = a0
    a1(1, 1) = a0(1, 1) * (1.0_dp + h)
    a1(2, 2) = a0(2, 2) * (1.0_dp - 0.5_dp * h)
    a1(3, 1) = a0(3, 1) + h * a0(3, 3)
    CALL cell_apply(a1, frac)
    CALL cell_energy_refresh()
    e1 = etotal
    IF (ionode) THEN
      WRITE(6, '(A,ES24.16)') 'CELL_APPLY strained E=', e1
      OPEN(71, FILE='CELL_APPLY_CHECK.dat', STATUS='REPLACE')
      WRITE(71, '(A,ES24.16)') 'energy ', e1
      WRITE(71, '(3ES24.16)') a1
      WRITE(71, '(I8)') ngrho_l
      DO ig = 1, ngrho_l
        WRITE(71, '(3I8)') inyh(1:3, ig)
      END DO
      CLOSE(71)
    END IF

    CALL cell_apply(a0, frac)
    CALL cell_energy_refresh()
    e2 = etotal
    err = ABS(e2 - e0)
    IF (ionode) WRITE(6, '(A,ES24.16)') 'CELL_APPLY restore dE=', err
    IF (err > 1.0e-10_dp) THEN
      IF (ionode) WRITE(6, '(A)') 'CELL_APPLY_CHECK FAIL restore'
      STOP
    END IF
    IF (ionode) WRITE(6, '(A)') 'CELL_APPLY_CHECK PASS'
  END SUBROUTINE cell_apply_run_check

  !==========================================================================
  ! cell_basis_rebuild
  !==========================================================================
  SUBROUTINE cell_basis_rebuild()
    CALL cell_opt_todo('cell_basis_rebuild')
  END SUBROUTINE cell_basis_rebuild

  !==========================================================================
  ! cell_basis_is_valid
  !==========================================================================
  LOGICAL FUNCTION cell_basis_is_valid()
    USE cell_types, ONLY: Gcutoff, hg, ngrho_l, ngpw_l, gamma_point
    USE kpoint_types, ONLY: hgk, ngk_l, nkpt
    USE mympi, ONLY: MPI_GlobMaxR2s
    REAL(KIND=dp) :: h_rho, h_pw
    INTEGER :: ik, m

    ! Density G vectors use the density tables. The wave-function set is the
    ! first ngpw_l local vectors, fixed with the Miller indices.
    h_rho = 0.0_dp
    h_pw = 0.0_dp
    IF (ngrho_l > 0) h_rho = MAXVAL(hg(1:ngrho_l))
    IF (ngpw_l > 0) h_pw = MAXVAL(hg(1:ngpw_l))
    IF (.NOT. gamma_point) THEN
      DO ik = 1, nkpt
        DO m = 1, ngk_l(ik)
          h_pw = MAX(h_pw, hgk(m, ik))
        END DO
      END DO
    END IF
    CALL MPI_GlobMaxR2s(h_rho)
    CALL MPI_GlobMaxR2s(h_pw)
    cell_basis_is_valid = &
         (h_rho <= cell_opt%basis_margin * Gcutoff%rho + 1.0e-8_dp) .AND. &
         (h_pw <= cell_opt%basis_margin * Gcutoff%pw + 1.0e-8_dp)
  END FUNCTION cell_basis_is_valid

END MODULE cell_update
