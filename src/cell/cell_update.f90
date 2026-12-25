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
  USE cell_opt_types, ONLY: cell_opt, cell_enable_table_margin
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: cell_apply, cell_basis_rebuild, cell_basis_is_valid
  PUBLIC :: cell_frac_from_atco, cell_energy_refresh, radial_tables_rebuild
  PUBLIC :: cell_apply_run_check
  PUBLIC :: cell_note_basis, cell_set_basis, cell_basis_matrix, cell_rebuilt

  LOGICAL, SAVE :: tables_ready_for_margin = .FALSE.
  LOGICAL, SAVE :: rebuilt_now = .FALSE.
  LOGICAL, SAVE :: basis_known = .FALSE.
  REAL(KIND=dp), SAVE :: a_basis(3, 3) = 0.0_dp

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
    CALL k_ewald_shells()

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

    rebuilt_now = .FALSE.
    ! A fixed plane wave past the table cannot be interpolated. Build a new
    ! basis for the present cell, then the form factors below are not used:
    ! cell_basis_rebuild computes them for the new set.
    IF (.NOT. cell_basis_is_valid()) THEN
      CALL cell_basis_rebuild()
      CALL tm_stop(TM_CELL_UPDATE)
      RETURN
    END IF

    IF (l_upf) THEN
      CALL form_factor_upf()
    ELSE
      CALL form_factor()
    END IF
    IF (any_nlcc) CALL nlcc_form_factor()
    CALL exp_igrxfactor()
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
  ! the strained cell, the cell and the Miller indices are written to
  ! CELL_APPLY_CHECK.dat for comparison with another run.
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

  SUBROUTINE cell_note_basis()
    USE cell_types, ONLY: a_cell
    a_basis = a_cell
    basis_known = .TRUE.
  END SUBROUTINE cell_note_basis

  SUBROUTINE cell_set_basis(a)
    REAL(KIND=dp), INTENT(IN) :: a(3, 3)
    a_basis = a
    basis_known = .TRUE.
  END SUBROUTINE cell_set_basis

  SUBROUTINE cell_basis_matrix(a)
    REAL(KIND=dp), INTENT(OUT) :: a(3, 3)
    a = a_basis
  END SUBROUTINE cell_basis_matrix

  LOGICAL FUNCTION cell_rebuilt()
    cell_rebuilt = rebuilt_now
  END FUNCTION cell_rebuilt

  !==========================================================================
  ! cell_basis_rebuild
  !--------------------------------------------------------------------------
  ! New plane waves for the present cell at the input cutoff. a_lattice stays
  ! the frozen unit. Orbitals are mapped by Miller index and reorthonormalized.
  !==========================================================================
  SUBROUTINE cell_basis_rebuild()
    USE cell_types, ONLY: a_cell, a_lattice, b_cell, cell_volume, cutoff, gamma_point, &
         gvec, hg, inyh, mapgp, ngpw, ngpw_l, ngrho_l, nrgrids, nrgrids_l, nrlead, &
         nrlead_l, nrxplane, Ggridinfo, use_user_mesh, user_mesh, Gcutoff
    USE electronic_state, ONLY: dir_prev, dorb, nspin_den, nstate, orb, rho, rho_g, v_pot
    USE fft_interface, ONLY: fft_plans_reset, prepare_fft
    USE fft_maps, ONLY: map_grid1d_m, map_grid1d_m_pw, map_grid1d_p, map_grid1d_p_pw, &
         max_fft, xscatter_fft_cat
    USE gvectors, ONLY: set_ngvectors, set_reciprocal
    USE ions_types, ONLY: any_nlcc, beta_g, beta_psi, eigr, eigr_pw, eigrxrhos, eigrxvps, &
         l_upf, rhos, vps
    USE kpoint_types, ONLY: beta_g_k, beta_psi_k, dorb_k, dir_prev_k, fft_idx_k, hgk, &
         igk, ngk, ngk_l, nkpt, orb_k
    USE kpoints, ONLY: kpt_apply_list_cutoff, kpt_build_basis, kpt_refresh_cell, &
         kpt_restore_cutoff
    USE mympi, ONLY: MPI_GlobSumC2, MPI_GlobSumI2
    USE nlcc, ONLY: nlcc_form_factor
    USE parallel_env, ONLY: ionode, ncpu
    USE pseudopotential, ONLY: nlpro, upf_nlpro
    USE pseudopotential_k, ONLY: build_twnl_k
    USE exp_igr, ONLY: exp_igrxfactor, form_factor, form_factor_upf
    USE restart_k, ONLY: k_restart_ortho
    USE set_cell, ONLY: set_r_grids
    USE total_energy, ONLY: hfx_kernel_reset
    USE hfx_k, ONLY: hfx_kernel_reset_k
    USE ace_module, ONLY: ace_finalize, ace_valid
    USE ace_k, ONLY: ace_k_valid
    USE wfn_initialize, ONLY: ortho_gs
    INTEGER :: ig, ix, iy, iz, nh1, nh2, nh3, j
    INTEGER, ALLOCATABLE :: mill(:, :)
    COMPLEX(KIND=dp), ALLOCATABLE :: coeff(:, :)
    COMPLEX(KIND=dp), ALLOCATABLE :: kcoeff(:), ksave(:)
    INTEGER, ALLOCATABLE :: kkey(:, :), kkey_loc(:, :)
    INTEGER :: nloc, nmax, ntot
    INTEGER :: ngpw_old

    IF (ionode) WRITE(6, '(A)') 'CELL BASIS REBUILD'
    rebuilt_now = .TRUE.

    ! Save Gamma coefficients by global mapgp, with the Miller index of each G.
    ngpw_old = ngpw
    IF (gamma_point) THEN
      ALLOCATE(mill(3, ngpw_old), coeff(ngpw_old, nstate))
      mill = 0
      coeff = (0.0_dp, 0.0_dp)
      nh1 = nrgrids(1) / 2 + 1
      nh2 = nrgrids(2) / 2 + 1
      nh3 = nrgrids(3) / 2 + 1
      DO ig = 1, ngpw_l
        mill(1, mapgp(ig)) = inyh(1, ig) - nh1
        mill(2, mapgp(ig)) = inyh(2, ig) - nh2
        mill(3, mapgp(ig)) = inyh(3, ig) - nh3
        coeff(mapgp(ig), :) = orb(ig, :)
      END DO
      CALL MPI_GlobSumI2(mill, 3 * ngpw_old)
      CALL MPI_GlobSumC2(coeff, ngpw_old * nstate)
    ELSE
      CALL save_k_coeffs(nloc, nmax, kkey_loc, ksave)
      CALL gather_k_coeffs(nloc, nmax, kkey_loc, ksave, ntot, kkey, kcoeff)
      CALL kpt_refresh_cell(b_cell, Gcutoff%rho)
    END IF

    CALL drop_basis_arrays()
    CALL fft_plans_reset()

    IF (use_user_mesh) THEN
      nrgrids = user_mesh
    ELSE
      CALL set_r_grids(a_cell, cutoff%rho, nrgrids)
    END IF
    IF (ANY(nrgrids < ncpu)) THEN
      IF (ionode) WRITE(6, '(A)') 'cell_basis_rebuild: mesh smaller than the number of ranks'
      STOP
    END IF

    IF (gamma_point) THEN
      CALL set_ngvectors()
      CALL set_reciprocal()
    ELSE
      CALL kpt_apply_list_cutoff(Gcutoff%pw)
      CALL set_ngvectors()
      CALL set_reciprocal()
      CALL kpt_restore_cutoff(Gcutoff%pw)
    END IF
    CALL prepare_fft()
    IF (.NOT. gamma_point) THEN
      CALL kpt_build_basis(ngpw_l, gvec(:, 1:ngpw_l), g0_stat_of(), &
           map_grid1d_p_pw, map_grid1d_m_pw)
    END IF

    IF (gamma_point) THEN
      ALLOCATE(orb(ngpw_l, nstate), dorb(ngpw_l, nstate))
      orb = (0.0_dp, 0.0_dp)
      dorb = (0.0_dp, 0.0_dp)
      IF (ASSOCIATED(dir_prev)) THEN
        DEALLOCATE(dir_prev)
        NULLIFY(dir_prev)
      END IF
      nh1 = nrgrids(1) / 2 + 1
      nh2 = nrgrids(2) / 2 + 1
      nh3 = nrgrids(3) / 2 + 1
      DO ig = 1, ngpw_l
        ix = inyh(1, ig) - nh1
        iy = inyh(2, ig) - nh2
        iz = inyh(3, ig) - nh3
        DO j = 1, ngpw_old
          IF (mill(1, j) == ix .AND. mill(2, j) == iy .AND. mill(3, j) == iz) THEN
            orb(ig, :) = coeff(j, :)
            EXIT
          END IF
        END DO
      END DO
      DEALLOCATE(mill, coeff)
      CALL ortho_gs(orb)
    ELSE
      IF (ALLOCATED(orb_k)) DEALLOCATE(orb_k)
      ALLOCATE(orb_k(ngkx_l_of(), nstate, nkpt))
      orb_k = (0.0_dp, 0.0_dp)
      IF (ALLOCATED(dorb_k)) DEALLOCATE(dorb_k)
      IF (ALLOCATED(dir_prev_k)) DEALLOCATE(dir_prev_k)
      CALL map_k_coeffs(ntot, kkey, kcoeff)
      DEALLOCATE(kkey, kcoeff, kkey_loc, ksave)
      CALL k_restart_ortho()
    END IF

    ALLOCATE(rho(max_fft, nspin_den), rho_g(ngrho_l, nspin_den))
    rho = 0.0_dp
    rho_g = (0.0_dp, 0.0_dp)

    IF (l_upf) THEN
      CALL form_factor_upf()
    ELSE
      CALL form_factor()
    END IF
    IF (any_nlcc) CALL nlcc_form_factor()
    CALL exp_igrxfactor()
    IF (l_upf) THEN
      CALL upf_nlpro()
    ELSE
      CALL nlpro()
    END IF
    IF (.NOT. gamma_point) CALL build_twnl_k()
    CALL hfx_kernel_reset()
    CALL hfx_kernel_reset_k()
    IF (use_ace_of()) THEN
      CALL ace_finalize()
      CALL status_ace_on()
    END IF
    ace_valid = .FALSE.
    ace_k_valid = .FALSE.
    a_basis = a_cell
    basis_known = .TRUE.
    IF (ionode) WRITE(6, '(A,I8,A,3I6)') '  plane waves ', ngpw, '  mesh ', nrgrids
  END SUBROUTINE cell_basis_rebuild

  LOGICAL FUNCTION g0_stat_of()
    USE cell_types, ONLY: g0_stat
    g0_stat_of = g0_stat
  END FUNCTION g0_stat_of

  INTEGER FUNCTION ngkx_l_of()
    USE kpoint_types, ONLY: ngkx_l
    ngkx_l_of = ngkx_l
  END FUNCTION ngkx_l_of

  LOGICAL FUNCTION use_ace_of()
    USE electronic_state, ONLY: use_ace
    use_ace_of = use_ace
  END FUNCTION use_ace_of

  SUBROUTINE status_ace_on()
    USE electronic_state, ONLY: status_ace
    status_ace = .TRUE.
  END SUBROUTINE status_ace_on

  SUBROUTINE drop_ptr_c1(p)
    COMPLEX(KIND=dp), POINTER :: p(:)
    IF (ASSOCIATED(p)) DEALLOCATE(p)
    NULLIFY(p)
  END SUBROUTINE drop_ptr_c1

  SUBROUTINE drop_basis_arrays()
    USE cell_types, ONLY: gvec, hg, inyh, mapgp, nrgrids_l, nrlead, nrlead_l, nrxplane, Ggridinfo
    USE electronic_state, ONLY: dorb, orb, rho, rho_g, v_pot
    USE fft_maps, ONLY: map_grid1d_m, map_grid1d_m_pw, map_grid1d_p, map_grid1d_p_pw, xscatter_fft_cat
    USE ions_types, ONLY: beta_g, beta_psi, eigr, eigr_pw, eigrxrhos, eigrxvps, rhos, vps
    USE kpoint_types, ONLY: beta_g_k, beta_psi_k, fft_idx_k, hgk, igk, ngk, ngk_l
    USE cell_types, ONLY: gamma_point

    IF (ASSOCIATED(orb)) DEALLOCATE(orb)
    IF (ASSOCIATED(dorb)) DEALLOCATE(dorb)
    IF (ASSOCIATED(rho)) DEALLOCATE(rho)
    IF (ASSOCIATED(rho_g)) DEALLOCATE(rho_g)
    IF (ASSOCIATED(v_pot)) DEALLOCATE(v_pot)
    NULLIFY(orb, dorb, rho, rho_g, v_pot)
    IF (ASSOCIATED(eigr)) DEALLOCATE(eigr)
    IF (ASSOCIATED(eigr_pw)) DEALLOCATE(eigr_pw)
    IF (ASSOCIATED(eigrxrhos)) DEALLOCATE(eigrxrhos)
    IF (ASSOCIATED(eigrxvps)) DEALLOCATE(eigrxvps)
    NULLIFY(eigr, eigr_pw, eigrxrhos, eigrxvps)
    IF (ASSOCIATED(beta_g)) DEALLOCATE(beta_g)
    IF (ASSOCIATED(beta_psi)) DEALLOCATE(beta_psi)
    NULLIFY(beta_g, beta_psi)
    IF (ASSOCIATED(vps)) DEALLOCATE(vps)
    IF (ASSOCIATED(rhos)) DEALLOCATE(rhos)
    NULLIFY(vps, rhos)
    IF (ASSOCIATED(gvec)) DEALLOCATE(gvec)
    IF (ASSOCIATED(hg)) DEALLOCATE(hg)
    IF (ASSOCIATED(inyh)) DEALLOCATE(inyh)
    IF (ASSOCIATED(mapgp)) DEALLOCATE(mapgp)
    IF (ASSOCIATED(nrlead)) DEALLOCATE(nrlead)
    IF (ASSOCIATED(nrxplane)) DEALLOCATE(nrxplane)
    IF (ASSOCIATED(nrgrids_l)) DEALLOCATE(nrgrids_l)
    IF (ASSOCIATED(nrlead_l)) DEALLOCATE(nrlead_l)
    IF (ASSOCIATED(Ggridinfo)) DEALLOCATE(Ggridinfo)
    NULLIFY(gvec, hg, inyh, mapgp, nrlead, nrxplane, nrgrids_l, nrlead_l, Ggridinfo)
    IF (ASSOCIATED(map_grid1d_p)) DEALLOCATE(map_grid1d_p)
    IF (ASSOCIATED(map_grid1d_m)) DEALLOCATE(map_grid1d_m)
    IF (ASSOCIATED(map_grid1d_p_pw)) DEALLOCATE(map_grid1d_p_pw)
    IF (ASSOCIATED(map_grid1d_m_pw)) DEALLOCATE(map_grid1d_m_pw)
    IF (ASSOCIATED(xscatter_fft_cat)) DEALLOCATE(xscatter_fft_cat)
    NULLIFY(map_grid1d_p, map_grid1d_m, map_grid1d_p_pw, map_grid1d_m_pw, xscatter_fft_cat)
    IF (.NOT. gamma_point) THEN
      IF (ALLOCATED(ngk_l)) DEALLOCATE(ngk_l)
      IF (ALLOCATED(ngk)) DEALLOCATE(ngk)
      IF (ALLOCATED(igk)) DEALLOCATE(igk)
      IF (ALLOCATED(fft_idx_k)) DEALLOCATE(fft_idx_k)
      IF (ALLOCATED(hgk)) DEALLOCATE(hgk)
      IF (ALLOCATED(beta_g_k)) DEALLOCATE(beta_g_k)
      IF (ALLOCATED(beta_psi_k)) DEALLOCATE(beta_psi_k)
    END IF
  END SUBROUTINE drop_basis_arrays

  ! Local k coefficients, keyed by (ik, ix, iy, iz, sign).
  SUBROUTINE save_k_coeffs(nloc, nmax, key, coeff)
    USE cell_types, ONLY: inyh, ngpw_l, nrgrids
    USE electronic_state, ONLY: nstate
    USE kpoint_types, ONLY: igk, ngk_l, nkpt, orb_k
    USE kpoints, ONLY: k_pool_owns
    USE mympi, ONLY: MPI_GlobMaxR2s
    USE parallel_env, ONLY: n_cp_grps
    INTEGER, INTENT(OUT) :: nloc, nmax
    INTEGER, ALLOCATABLE, INTENT(OUT) :: key(:, :)
    COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT) :: coeff(:)
    INTEGER :: ik, m, ib, slot, nh1, nh2, nh3, isign, n
    REAL(KIND=dp) :: nreal

    nloc = 0
    DO ik = 1, nkpt
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) CYCLE
      END IF
      nloc = nloc + ngk_l(ik) * nstate
    END DO
    nreal = REAL(nloc, KIND=dp)
    CALL MPI_GlobMaxR2s(nreal)
    nmax = NINT(nreal)
    IF (nmax < 1) nmax = 1
    ALLOCATE(key(5, nmax), coeff(nmax))
    key = 0
    coeff = (0.0_dp, 0.0_dp)
    nh1 = nrgrids(1) / 2 + 1
    nh2 = nrgrids(2) / 2 + 1
    nh3 = nrgrids(3) / 2 + 1
    n = 0
    DO ik = 1, nkpt
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) CYCLE
      END IF
      DO ib = 1, nstate
        DO m = 1, ngk_l(ik)
          slot = igk(m, ik)
          IF (slot <= ngpw_l) THEN
            isign = 1
          ELSE
            slot = slot - ngpw_l
            isign = -1
          END IF
          n = n + 1
          key(1, n) = ik
          key(2, n) = isign * (inyh(1, slot) - nh1)
          key(3, n) = isign * (inyh(2, slot) - nh2)
          key(4, n) = isign * (inyh(3, slot) - nh3)
          key(5, n) = ib
          coeff(n) = orb_k(m, ib, ik)
        END DO
      END DO
    END DO
  END SUBROUTINE save_k_coeffs

  SUBROUTINE gather_k_coeffs(nloc, nmax, key_loc, coeff_loc, ntot, key, coeff)
    USE mympi, ONLY: MPI_IBcast, MPI_RBcast, MPI_RecvC, MPI_RecvI, MPI_SendC, MPI_SendI
    USE parallel_env, ONLY: icpu, ncpu
    INTEGER, INTENT(IN) :: nloc, nmax
    INTEGER, INTENT(IN) :: key_loc(:, :)
    COMPLEX(KIND=dp), INTENT(IN) :: coeff_loc(:)
    INTEGER, INTENT(OUT) :: ntot
    INTEGER, ALLOCATABLE, INTENT(OUT) :: key(:, :)
    COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT) :: coeff(:)
    INTEGER :: ip, base
    INTEGER, ALLOCATABLE :: key_flat(:)
    REAL(KIND=dp), ALLOCATABLE :: coeff_re(:)

    ntot = nmax * ncpu
    ALLOCATE(key(5, ntot), coeff(ntot), key_flat(5 * ntot), coeff_re(2 * ntot))
    key = 0
    coeff = (0.0_dp, 0.0_dp)
    IF (icpu == 1) THEN
      key(:, 1:nmax) = key_loc
      coeff(1:nmax) = coeff_loc
      DO ip = 2, ncpu
        base = (ip - 1) * nmax
        CALL MPI_RecvI(key(1, base + 1), 5 * nmax, ip, 7100 + ip)
        CALL MPI_RecvC(coeff(base + 1), nmax, ip, 7200 + ip)
      END DO
    ELSE
      CALL MPI_SendI(key_loc, 5 * nmax, 1, 7100 + icpu)
      CALL MPI_SendC(coeff_loc, nmax, 1, 7200 + icpu)
    END IF
    key_flat = RESHAPE(key, [5 * ntot])
    CALL MPI_IBcast(key_flat, 5 * ntot)
    key = RESHAPE(key_flat, [5, ntot])
    coeff_re(1:2 * ntot:2) = REAL(coeff, KIND=dp)
    coeff_re(2:2 * ntot:2) = AIMAG(coeff)
    CALL MPI_RBcast(coeff_re, 2 * ntot)
    coeff = CMPLX(coeff_re(1:2 * ntot:2), coeff_re(2:2 * ntot:2), KIND=dp)
    DEALLOCATE(key_flat, coeff_re)
  END SUBROUTINE gather_k_coeffs

  SUBROUTINE map_k_coeffs(ntot, key, coeff)
    USE cell_types, ONLY: inyh, ngpw_l, nrgrids
    USE electronic_state, ONLY: nstate
    USE kpoint_types, ONLY: igk, ngk_l, nkpt, orb_k
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: n_cp_grps
    INTEGER, INTENT(IN) :: ntot, key(:, :)
    COMPLEX(KIND=dp), INTENT(IN) :: coeff(:)
    INTEGER :: ik, m, ib, slot, nh1, nh2, nh3, isign, ix, iy, iz, j

    nh1 = nrgrids(1) / 2 + 1
    nh2 = nrgrids(2) / 2 + 1
    nh3 = nrgrids(3) / 2 + 1
    DO ik = 1, nkpt
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) CYCLE
      END IF
      DO m = 1, ngk_l(ik)
        slot = igk(m, ik)
        IF (slot <= ngpw_l) THEN
          isign = 1
        ELSE
          slot = slot - ngpw_l
          isign = -1
        END IF
        ix = isign * (inyh(1, slot) - nh1)
        iy = isign * (inyh(2, slot) - nh2)
        iz = isign * (inyh(3, slot) - nh3)
        DO ib = 1, nstate
          DO j = 1, ntot
            IF (key(1, j) == ik .AND. key(5, j) == ib .AND. &
                 key(2, j) == ix .AND. key(3, j) == iy .AND. key(4, j) == iz) THEN
              orb_k(m, ib, ik) = coeff(j)
              EXIT
            END IF
          END DO
        END DO
      END DO
    END DO
  END SUBROUTINE map_k_coeffs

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
    IF (gamma_point) THEN
      IF (ngpw_l > 0) h_pw = MAXVAL(hg(1:ngpw_l))
    ELSE
      ! With k points the G list reaches (sqrt(Gcut) + kmax)**2, past the
      ! wavefunction tables by design. Only |k+G|**2 of the basis counts.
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
