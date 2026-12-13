! -----------------------------------------------------------------------------
! Phase 4 / Davidson (Spec §8 Phase 4): fixed-potential validation in the
! real code after the existing minimizer has converged.
!
! Purpose
!   Freeze V_POT (already built on the last minimizer step), form the occupied
!   reference eigenvalues of <psi_min|H|psi_min>, then run Davidson from
!   (a) smooth random starts and (b) the converged orbitals. Report against
!   Spec §9 (eig ≤ 1e-8 Ha, subspace SVD ≥ 1-1e-8, density match, warm 1–2 iters).
!
! Public
!   davidson_fixed_pot_validate
!
! Date: 2026-11-09 (Davidson Phase 4)
! -----------------------------------------------------------------------------
MODULE davidson_validate
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: davidson_fixed_pot_validate

CONTAINS

  ! Thin wrapper so davidson_solve_gamma can take PROCEDURE(apply_h_iface).
  SUBROUTINE apply_h_frozen(nvec, psi_in, hpsi_out)
    USE apply_h_mod, ONLY: apply_H
    INTEGER, INTENT(IN) :: nvec
    COMPLEX(dp), INTENT(IN)  :: psi_in(:,:)
    COMPLEX(dp), INTENT(OUT) :: hpsi_out(:,:)
    CALL apply_H(nvec, psi_in, hpsi_out)
  END SUBROUTINE apply_h_frozen

  !==========================================================================
  SUBROUTINE davidson_fixed_pot_validate()
  !--------------------------------------------------------------------------
  ! Purpose: Spec §8 Phase 4 acceptance checks at the frozen converged potential.
  ! Called once after wfn_opt converges when davidson_fixed_pot_test is true.
  !==========================================================================
    USE parallel_env, ONLY: ionode, n_cp_grps
    USE cell_types, ONLY: g0_stat, g0_ip, hg, ngpw_l, nnr1, twopibya2
    USE electronic_state, ONLY: orb, nstate, rho, is_hybrid_func, V_POT
    USE ions_types, ONLY: eigrxvps
    USE mympi, ONLY: MPI_RBcasts, MPI_GlobMaxR2s
    USE davidson_kernels, ONLY: dav_overlap_gamma
    USE davidson_solver, ONLY: davidson_solve_gamma
    USE density, ONLY: eval_density, rhor2g
    USE potential, ONLY: eval_pot
    USE xc, ONLY: cal_vpot_ex
    USE pseudopotential, ONLY: pp_energy
    USE apply_h_mod, ONLY: apply_H
    IMPLICIT NONE

    INTEGER :: npw, npwx, nb, nocc, n_hpsi_a, n_hpsi_b, n_not_a, n_not_b
    INTEGER :: n_iter_a, n_iter_b, info, lwork
    INTEGER, PARAMETER :: ndim = 4, it_max = 100
    REAL(dp), PARAMETER :: ethr = 1.0e-10_dp
    REAL(dp), PARAMETER :: tol_eig = 1.0e-8_dp
    REAL(dp), PARAMETER :: tol_svd = 1.0e-8_dp
    ! Spec §8 Phase 4 asks densities to "equal"; no numeric table entry in §9.
    ! Pointwise max on the FFT grid is typically ~1e-6 after subspace match to 1e-8.
    REAL(dp), PARAMETER :: tol_rho = 1.0e-5_dp

    COMPLEX(dp), ALLOCATABLE :: psi_min(:,:), psi_dav(:,:), hpsi(:,:)
    REAL(dp), ALLOCATABLE :: kin(:), h_diag(:), eps_ref(:), eps_a(:), eps_b(:)
    REAL(dp), ALLOCATABLE :: Hr(:,:), rho_min(:,:), work(:), sing(:)
    REAL(dp) :: vloc_avg, eig_err_a, eig_err_b, smin_a, smin_b, drho_max
    REAL(dp) :: dum_u(1, 1), dum_vt(1, 1)
    LOGICAL :: ok_a, ok_b, ok_svd_a, ok_svd_b, ok_rho_a, ok_rho_b, ok_warm, all_ok
    CHARACTER(LEN=160) :: detail

    IF (is_hybrid_func) THEN
      IF (ionode) WRITE(6,'(A)') &
           'davidson_fixed_pot_validate: hybrids not available for Davidson (Phases 1–5)'
      STOP
    END IF
    IF (n_cp_grps /= 1) THEN
      IF (ionode) WRITE(6,'(A)') &
           'davidson_fixed_pot_validate: requires n_cp_grps = 1'
      STOP
    END IF
    IF (.NOT. ASSOCIATED(V_POT) .OR. .NOT. ASSOCIATED(orb) .OR. .NOT. ASSOCIATED(rho)) THEN
      IF (ionode) WRITE(6,'(A)') 'davidson_fixed_pot_validate: V_POT/orb/rho not ready'
      STOP
    END IF

    npw = ngpw_l
    npwx = ngpw_l
    nb = nstate
    nocc = nstate

    IF (ionode) THEN
      WRITE(6,'(A)') '==== Davidson Phase 4 fixed-potential validation ===='
      WRITE(6,'(A,I0,A,I0)') '  ngpw_l=', npw, '  nstate/nocc=', nocc
    END IF

    ALLOCATE(psi_min(npwx, nb), psi_dav(npwx, nb), hpsi(npwx, nb))
    ALLOCATE(kin(npw), h_diag(npw), eps_ref(nb), eps_a(nb), eps_b(nb))
    ALLOCATE(Hr(nb, nb), rho_min(SIZE(rho, 1), SIZE(rho, 2)))
    ALLOCATE(sing(nb))

    psi_min = orb(1:npwx, 1:nb)

    ! Rebuild density + KS potential from the final minimizer orbitals so the
    ! frozen V_POT is consistent with psi_min (last PCG step may have moved orb
    ! after the potential of that iteration was built).
    CALL eval_density
    CALL rhor2g
    CALL eval_pot
    CALL cal_vpot_ex
    CALL pp_energy
    rho_min = rho

    ! kin and h_diag in Ha (Spec §5.4)
    kin(1:npw) = 0.5_dp * twopibya2 * hg(1:npw)
    IF (g0_stat) THEN
      vloc_avg = REAL(eigrxvps(1), dp)
    ELSE
      vloc_avg = 0.0_dp
    END IF
    CALL MPI_RBcasts(vloc_avg, g0_ip)
    h_diag(1:npw) = kin(1:npw) + vloc_avg

    ! Reference: eigenvalues of occupied <psi_min|H|psi_min>
    CALL apply_H(nb, psi_min, hpsi)
    CALL dav_overlap_gamma(npw, npwx, nb, psi_min, nb, hpsi, Hr, nb)
    Hr = 0.5_dp * (Hr + TRANSPOSE(Hr))
    lwork = -1
    ALLOCATE(work(1))
    CALL DSYEV('N', 'U', nb, Hr, nb, eps_ref, work, lwork, info)
    lwork = MAX(3 * nb, INT(work(1)))
    DEALLOCATE(work)
    ALLOCATE(work(lwork))
    CALL DSYEV('N', 'U', nb, Hr, nb, eps_ref, work, lwork, info)
    IF (info /= 0) THEN
      IF (ionode) WRITE(6,*) 'davidson_fixed_pot_validate: DSYEV(ref) failed', info
      STOP
    END IF
    DEALLOCATE(work)
    IF (ionode) THEN
      WRITE(6,'(A)') '  eps_ref (Ha):'
      WRITE(6,'(4X,8F12.6)') eps_ref(1:nb)
    END IF

    ! ---- (a) cold start from smooth random --------------------------------
    CALL smooth_random_start(npw, kin, nb, 2026, psi_dav)
    CALL davidson_solve_gamma(npw, npwx, nb, nocc, psi_dav, eps_a, h_diag, kin, &
         ethr, ndim, it_max, 'safe', apply_h_frozen, n_hpsi_a, n_not_a, n_iter_a)
    eig_err_a = MAXVAL(ABS(eps_a(1:nocc) - eps_ref(1:nocc)))
    CALL subspace_smin(npw, npwx, nocc, psi_min, psi_dav, smin_a)
    CALL density_maxdiff(psi_dav, rho_min, drho_max)
    ok_a = (eig_err_a <= tol_eig) .AND. (n_not_a == 0)
    ok_svd_a = (smin_a >= 1.0_dp - tol_svd)
    ok_rho_a = (drho_max <= tol_rho)
    IF (ionode) THEN
      WRITE(detail, '(A,ES10.2,A,I0,A,I0,A,I0,A)') '(eig ', eig_err_a, &
           ', iters=', n_iter_a, ', H|v>=', n_hpsi_a, ', notconv=', n_not_a, ')'
      CALL report('P4a occupied eigenvalues vs <psi|H|psi>', ok_a, detail)
      WRITE(detail, '(A,ES10.2,A)') '(s_min ', smin_a, ')'
      CALL report('P4a occupied subspace SVD s_min', ok_svd_a, detail)
      WRITE(detail, '(A,ES10.2,A)') '(max|drho| ', drho_max, ')'
      CALL report('P4a density vs minimizer', ok_rho_a, detail)
    END IF

    ! ---- (b) warm start from converged orbitals ---------------------------
    psi_dav = psi_min
    CALL davidson_solve_gamma(npw, npwx, nb, nocc, psi_dav, eps_b, h_diag, kin, &
         ethr, ndim, it_max, 'safe', apply_h_frozen, n_hpsi_b, n_not_b, n_iter_b)
    eig_err_b = MAXVAL(ABS(eps_b(1:nocc) - eps_ref(1:nocc)))
    CALL subspace_smin(npw, npwx, nocc, psi_min, psi_dav, smin_b)
    CALL density_maxdiff(psi_dav, rho_min, drho_max)
    ok_b = (eig_err_b <= tol_eig) .AND. (n_not_b == 0)
    ok_svd_b = (smin_b >= 1.0_dp - tol_svd)
    ok_rho_b = (drho_max <= tol_rho)
    ok_warm = (n_iter_b <= 2) .AND. (n_hpsi_b <= n_hpsi_a)
    IF (ionode) THEN
      WRITE(detail, '(A,ES10.2,A,I0,A,I0,A,I0,A)') '(eig ', eig_err_b, &
           ', iters=', n_iter_b, ', H|v>=', n_hpsi_b, ', notconv=', n_not_b, ')'
      CALL report('P4b occupied eigenvalues vs <psi|H|psi> (warm)', ok_b, detail)
      WRITE(detail, '(A,ES10.2,A)') '(s_min ', smin_b, ')'
      CALL report('P4b occupied subspace SVD s_min', ok_svd_b, detail)
      WRITE(detail, '(A,ES10.2,A)') '(max|drho| ', drho_max, ')'
      CALL report('P4b density vs minimizer', ok_rho_b, detail)
      WRITE(detail, '(A,I0,A,I0,A,I0,A)') '(iters ', n_iter_b, ', H|v> warm ', &
           n_hpsi_b, ', cold ', n_hpsi_a, ')'
      CALL report('P4b warm start converges in 1-2 iterations', ok_warm, detail)
    END IF

    ! Restore minimizer orbitals / density for any later use
    orb(1:npwx, 1:nb) = psi_min
    rho = rho_min

    all_ok = ok_a .AND. ok_svd_a .AND. ok_rho_a .AND. ok_b .AND. ok_svd_b .AND. &
             ok_rho_b .AND. ok_warm
    IF (ionode) THEN
      IF (all_ok) THEN
        WRITE(6,'(A)') 'ALL PHASE 4 FIXED-POTENTIAL CHECKS PASSED'
      ELSE
        WRITE(6,'(A)') 'SOME PHASE 4 FIXED-POTENTIAL CHECKS FAILED'
      END IF
      WRITE(6,'(A)') '==== End Davidson Phase 4 validation ===='
    END IF

    DEALLOCATE(psi_min, psi_dav, hpsi, kin, h_diag, eps_ref, eps_a, eps_b)
    DEALLOCATE(Hr, rho_min, sing)
    IF (.NOT. all_ok) STOP 1

  CONTAINS

    SUBROUTINE report(name, pass, msg)
      CHARACTER(LEN=*), INTENT(IN) :: name, msg
      LOGICAL, INTENT(IN) :: pass
      IF (pass) THEN
        WRITE(6,'(A,A,1X,A)') '[PASS] ', TRIM(name), TRIM(msg)
      ELSE
        WRITE(6,'(A,A,1X,A)') '[FAIL] ', TRIM(name), TRIM(msg)
      END IF
    END SUBROUTINE report

    SUBROUTINE smooth_random_start(npw_l, kin_l, ncol, seed, C)
      INTEGER, INTENT(IN) :: npw_l, ncol, seed
      REAL(dp), INTENT(IN) :: kin_l(npw_l)
      COMPLEX(dp), INTENT(OUT) :: C(npw_l, ncol)
      INTEGER :: i, j, s
      REAL(dp) :: r1, r2
      s = seed
      DO j = 1, ncol
        DO i = 1, npw_l
          s = MOD(1103515245 * s + 12345, 2147483647)
          r1 = REAL(s, dp) / 2147483647.0_dp - 0.5_dp
          s = MOD(1103515245 * s + 12345, 2147483647)
          r2 = REAL(s, dp) / 2147483647.0_dp - 0.5_dp
          C(i, j) = CMPLX(r1, r2, KIND=dp) / (1.0_dp + kin_l(i))
        END DO
      END DO
      IF (g0_stat) C(1, :) = CMPLX(REAL(C(1, :), dp), 0.0_dp, KIND=dp)
    END SUBROUTINE smooth_random_start

    SUBROUTINE subspace_smin(npw_l, npwx_l, nocc_l, A, B, smin)
      ! Smallest singular value of A^+ B (Gamma metric). Degenerate-safe.
      INTEGER, INTENT(IN) :: npw_l, npwx_l, nocc_l
      COMPLEX(dp), INTENT(IN) :: A(npwx_l, *), B(npwx_l, *)
      REAL(dp), INTENT(OUT) :: smin
      REAL(dp), ALLOCATABLE :: M(:,:), wsing(:), wrk(:)
      INTEGER :: info2, lwrk
      ALLOCATE(M(nocc_l, nocc_l), wsing(nocc_l))
      CALL dav_overlap_gamma(npw_l, npwx_l, nocc_l, A, nocc_l, B, M, nocc_l)
      lwrk = -1
      ALLOCATE(wrk(1))
      CALL DGESVD('N', 'N', nocc_l, nocc_l, M, nocc_l, wsing, dum_u, 1, dum_vt, 1, &
           wrk, lwrk, info2)
      lwrk = MAX(5 * nocc_l, INT(wrk(1)))
      DEALLOCATE(wrk)
      ALLOCATE(wrk(lwrk))
      CALL dav_overlap_gamma(npw_l, npwx_l, nocc_l, A, nocc_l, B, M, nocc_l)
      CALL DGESVD('N', 'N', nocc_l, nocc_l, M, nocc_l, wsing, dum_u, 1, dum_vt, 1, &
           wrk, lwrk, info2)
      IF (info2 /= 0) THEN
        IF (ionode) WRITE(6,*) 'subspace_smin: DGESVD failed', info2
        smin = 0.0_dp
      ELSE
        smin = MINVAL(wsing)
      END IF
      DEALLOCATE(M, wsing, wrk)
    END SUBROUTINE subspace_smin

    SUBROUTINE density_maxdiff(psi_use, rho_ref, dmax)
      COMPLEX(dp), INTENT(IN) :: psi_use(npwx, nb)
      REAL(dp), INTENT(IN) :: rho_ref(:,:)
      REAL(dp), INTENT(OUT) :: dmax
      INTEGER :: i, isp
      orb(1:npwx, 1:nb) = psi_use
      CALL eval_density
      dmax = 0.0_dp
      DO isp = 1, SIZE(rho, 2)
        DO i = 1, nnr1
          dmax = MAX(dmax, ABS(rho(i, isp) - rho_ref(i, isp)))
        END DO
      END DO
      CALL MPI_GlobMaxR2s(dmax)
    END SUBROUTINE density_maxdiff

  END SUBROUTINE davidson_fixed_pot_validate

END MODULE davidson_validate
