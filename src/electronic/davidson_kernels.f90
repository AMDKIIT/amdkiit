! -----------------------------------------------------------------------------
! Phase 2 / Davidson (Spec §5.2–5.5, §6.2): storage-dependent linear-algebra
! kernels for the block Davidson eigensolver.
!
! Purpose
!   All Gamma vs k-point differences in large-vector algebra live here.
!   The Phase 3 driver will call these routines and never branch on storage
!   itself (mirrors docs/davidson/davidson_reference.py PART B).
!
! Public routines
!   dav_overlap_gamma / dav_overlap_k
!   dav_rotate_gamma  / dav_rotate_k
!   dav_small_eigh_gamma / dav_small_eigh_k
!   dav_orthonormalize_gamma / dav_orthonormalize_k   (ONE Cholesky-QR pass)
!   dav_precondition   (modes 'safe' and 'tpa')
!
! Driver variants (Spec §6.2)
!   Option (b): this tree has no .F90 preprocessor, so Phase 3 will provide
!   two drivers (davidson_solve_gamma / _k) with identical step banners.
!
! Kinds / MPI (from CODEBASE_MAP)
!   kinds%dp ; cell_types%g0_stat for the Gamma G=0 DGER ;
!   mympi MPI_GlobSumR2 / MPI_GlobSumC / MPI_RBcast / MPI_IBcast.
!   Leading dimension: npwx = ngpw_l today (no padding).
!
! Date: 2026-11-09 (Davidson Phase 2)
! -----------------------------------------------------------------------------
MODULE davidson_kernels
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE

  PUBLIC :: dav_overlap_gamma, dav_overlap_k
  PUBLIC :: dav_rotate_gamma, dav_rotate_k
  PUBLIC :: dav_small_eigh_gamma, dav_small_eigh_k
  PUBLIC :: dav_orthonormalize_gamma, dav_orthonormalize_k
  PUBLIC :: dav_precondition

  ! Named constants (Spec §5.4, §5.5 / reference script)
  REAL(dp), PARAMETER :: e0_precond = 0.5_dp       ! Ha; safe-preconditioner scale (= 1 Ry)
  REAL(dp), PARAMETER :: drop_tol = 1.0e-10_dp     ! relative eig drop threshold
  REAL(dp), PARAMETER :: cond_max_cholqr = 1.0e8_dp ! above this -> eigen-fallback
  REAL(dp), PARAMETER :: tpa_scale = 1.5_dp        ! Teter–Payne–Allan scale

CONTAINS

  !==========================================================================
  ! dav_overlap_gamma
  !--------------------------------------------------------------------------
  ! Purpose: S = <A|B> in the Gamma half-sphere metric, summed over ranks.
  ! Equation (Spec §5.2):
  !   S = 2 * Re(A^+ B) - a0 b0^T
  !   DGEMM on the real view (2*npw rows) + DGER(-1) on the G=0 owner, then
  !   MPI_GlobSumR2. Why the factor 2 and the G=0 correction: each stored G≠0
  !   stands for the pair {G,-G}; G=0 must not be double-counted.
  ! Arguments:
  !   npw,npwx (in) local PW count and leading dim (npwx >= npw)
  !   na,A     (in) left block, complex(npwx,na)
  !   nb,B     (in) right block, complex(npwx,nb)
  !   S,lds    (out) real overlap (lds,nb), lds >= na
  ! Parallelization: local DGEMM/DGER then MPI_GlobSumR2 over active_comm.
  ! Gamma vs k: this is the Gamma (real S) variant.
  !==========================================================================
  SUBROUTINE dav_overlap_gamma(npw, npwx, na, A, nb, B, S, lds)
    USE cell_types, ONLY: g0_stat
    USE mympi, ONLY: MPI_GlobSumR2
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npw, npwx, na, nb, lds
    COMPLEX(dp), INTENT(IN) :: A(npwx, *), B(npwx, *)
    REAL(dp), INTENT(OUT) :: S(lds, *)
    INTEGER :: j

    S(1:na, 1:nb) = 0.0_dp
    IF (npw > 0 .AND. na > 0 .AND. nb > 0) THEN
      ! Real view: leading dim 2*npwx, row count 2*npw (padding rows excluded).
      CALL DGEMM('T', 'N', na, nb, 2*npw, 2.0_dp, A, 2*npwx, B, 2*npwx, &
           0.0_dp, S, lds)
      ! G=0 correction only on the owning rank (local index 1).
      IF (g0_stat) THEN
        CALL DGER(na, nb, -1.0_dp, A(1, 1), 2*npwx, B(1, 1), 2*npwx, S, lds)
      END IF
    END IF
    CALL MPI_GlobSumR2(S, lds*nb)
    ! Zero any unused leading rows the caller may read.
    DO j = 1, nb
      IF (lds > na) S(na+1:lds, j) = 0.0_dp
    END DO
  END SUBROUTINE dav_overlap_gamma

  !==========================================================================
  ! dav_overlap_k
  !--------------------------------------------------------------------------
  ! Purpose: S = A^+ B over the full sphere (complex Hermitian), MPI-summed.
  ! Equation (Spec §5.2): S = A^+ B via ZGEMM('C','N', ...).
  !==========================================================================
  SUBROUTINE dav_overlap_k(npw, npwx, na, A, nb, B, S, lds)
    USE mympi, ONLY: MPI_GlobSumC2, active_comm
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npw, npwx, na, nb, lds
    COMPLEX(dp), INTENT(IN) :: A(npwx, *), B(npwx, *)
    COMPLEX(dp), INTENT(OUT) :: S(lds, *)
    INTEGER :: j

    S(1:na, 1:nb) = (0.0_dp, 0.0_dp)
    IF (npw > 0 .AND. na > 0 .AND. nb > 0) THEN
      CALL ZGEMM('C', 'N', na, nb, npw, (1.0_dp, 0.0_dp), A, npwx, B, npwx, &
           (0.0_dp, 0.0_dp), S, lds)
    END IF
    CALL MPI_GlobSumC2(S, lds*nb, active_comm)
    DO j = 1, nb
      IF (lds > na) S(na+1:lds, j) = (0.0_dp, 0.0_dp)
    END DO
  END SUBROUTINE dav_overlap_k

  !==========================================================================
  ! dav_rotate_gamma
  !--------------------------------------------------------------------------
  ! Purpose: C = alpha * A * Y + beta * C with real Y (Gamma).
  ! Equation: one DGEMM on the real views (Spec §5.3). Local; no MPI.
  ! Why real view: Y is real, so rotating complex PW coeffs is a real GEMM of
  !   size (2*npw) x nc. Padding rows npw+1..npwx are not touched as source
  !   rows (row count = 2*npw).
  !==========================================================================
  SUBROUTINE dav_rotate_gamma(npw, npwx, na, A, Y, ldy, nc, alpha, beta, C)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npw, npwx, na, ldy, nc
    COMPLEX(dp), INTENT(IN) :: A(npwx, *)
    REAL(dp), INTENT(IN) :: Y(ldy, *), alpha, beta
    COMPLEX(dp), INTENT(INOUT) :: C(npwx, *)

    IF (npw <= 0 .OR. nc <= 0) RETURN
    CALL DGEMM('N', 'N', 2*npw, nc, na, alpha, A, 2*npwx, Y, ldy, beta, C, 2*npwx)
  END SUBROUTINE dav_rotate_gamma

  !==========================================================================
  ! dav_rotate_k
  !--------------------------------------------------------------------------
  ! Purpose: C = alpha * A * Y + beta * C with complex Y (k-point).
  !==========================================================================
  SUBROUTINE dav_rotate_k(npw, npwx, na, A, Y, ldy, nc, alpha, beta, C)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npw, npwx, na, ldy, nc
    COMPLEX(dp), INTENT(IN) :: A(npwx, *), Y(ldy, *), alpha, beta
    COMPLEX(dp), INTENT(INOUT) :: C(npwx, *)

    IF (npw <= 0 .OR. nc <= 0) RETURN
    CALL ZGEMM('N', 'N', npw, nc, na, alpha, A, npwx, Y, ldy, beta, C, npwx)
  END SUBROUTINE dav_rotate_k

  !==========================================================================
  ! dav_small_eigh_gamma
  !--------------------------------------------------------------------------
  ! Purpose: lowest nb eigenpairs of real-symmetric Hr (Spec §5.3).
  ! Equation: Hr y_n = theta_n y_n, n = 1..nb.
  ! Implementation note: Spec suggests DSYEVR(RANGE='I'); we use DSYEV on a
  !   copy and take the first nb eigenvalues (ascending). Equivalent for the
  !   small m of Davidson, and avoids a SIGILL seen with OpenBLAS DSYEVR on
  !   some Darwin hosts. Hr is not modified. Solved on rank 0 + broadcast.
  !==========================================================================
  SUBROUTINE dav_small_eigh_gamma(m, Hr, ldh, nb, theta, Y, ldy)
    USE mympi, ONLY: MPI_RBcast, MPI_get_cpuid
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: m, ldh, nb, ldy
    REAL(dp), INTENT(IN) :: Hr(ldh, *)
    REAL(dp), INTENT(OUT) :: theta(*), Y(ldy, *)
    REAL(dp), ALLOCATABLE :: Acopy(:,:), work(:), wfull(:), Zfull(:,:)
    INTEGER :: icpu, info, lwork, j

    ALLOCATE(Acopy(m, m), wfull(m), Zfull(m, m))
    CALL MPI_get_cpuid(icpu)

    IF (icpu == 1) THEN
      Acopy = Hr(1:m, 1:m)
      lwork = -1
      ALLOCATE(work(1))
      CALL DSYEV('V', 'U', m, Acopy, m, wfull, work, lwork, info)
      lwork = MAX(3*m, INT(work(1)))
      DEALLOCATE(work)
      ALLOCATE(work(lwork))
      Acopy = Hr(1:m, 1:m)
      CALL DSYEV('V', 'U', m, Acopy, m, wfull, work, lwork, info)
      IF (info /= 0) THEN
        WRITE(6,*) 'dav_small_eigh_gamma: DSYEV failed, info=', info
        STOP
      END IF
      theta(1:nb) = wfull(1:nb)
      DO j = 1, nb
        Y(1:m, j) = Acopy(1:m, j)
        IF (ldy > m) Y(m+1:ldy, j) = 0.0_dp
      END DO
      DEALLOCATE(work)
    END IF

    CALL MPI_RBcast(theta, nb)
    CALL MPI_RBcast(Y, ldy*nb)
    DEALLOCATE(Acopy, wfull, Zfull)
  END SUBROUTINE dav_small_eigh_gamma

  !==========================================================================
  ! dav_small_eigh_k
  !--------------------------------------------------------------------------
  ! Purpose: lowest nb eigenpairs of Hermitian Hr via ZHEEV (Spec §5.3).
  ! Same DSYEVR→DSYEV rationale as the Gamma path (portability).
  !==========================================================================
  SUBROUTINE dav_small_eigh_k(m, Hr, ldh, nb, theta, Y, ldy)
    USE mpi, ONLY: MPI_BCAST, MPI_DOUBLE_COMPLEX
    USE mympi, ONLY: active_comm, MPI_RBcast, MPI_get_cpuid
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: m, ldh, nb, ldy
    COMPLEX(dp), INTENT(IN) :: Hr(ldh, *)
    REAL(dp), INTENT(OUT) :: theta(*)
    COMPLEX(dp), INTENT(OUT) :: Y(ldy, *)
    COMPLEX(dp), ALLOCATABLE :: Acopy(:,:), work(:)
    REAL(dp), ALLOCATABLE :: wfull(:), rwork(:)
    INTEGER :: icpu, info, lwork, i_err, j

    ALLOCATE(Acopy(m, m), wfull(m))
    CALL MPI_get_cpuid(icpu)

    IF (icpu == 1) THEN
      Acopy = Hr(1:m, 1:m)
      lwork = -1
      ALLOCATE(work(1), rwork(3*m))
      CALL ZHEEV('V', 'U', m, Acopy, m, wfull, work, lwork, rwork, info)
      lwork = MAX(2*m, INT(REAL(work(1))))
      DEALLOCATE(work)
      ALLOCATE(work(lwork))
      Acopy = Hr(1:m, 1:m)
      CALL ZHEEV('V', 'U', m, Acopy, m, wfull, work, lwork, rwork, info)
      IF (info /= 0) THEN
        WRITE(6,*) 'dav_small_eigh_k: ZHEEV failed, info=', info
        STOP
      END IF
      theta(1:nb) = wfull(1:nb)
      DO j = 1, nb
        Y(1:m, j) = Acopy(1:m, j)
        IF (ldy > m) Y(m+1:ldy, j) = (0.0_dp, 0.0_dp)
      END DO
      DEALLOCATE(work, rwork)
    END IF

    CALL MPI_RBcast(theta, nb)
    CALL MPI_BCAST(Y, ldy*nb, MPI_DOUBLE_COMPLEX, 0, active_comm, i_err)
    IF (i_err /= 0) THEN
      WRITE(6,*) 'dav_small_eigh_k: broadcast of Y failed, i_err=', i_err
      STOP
    END IF
    DEALLOCATE(Acopy, wfull)
  END SUBROUTINE dav_small_eigh_k

  !==========================================================================
  ! dav_orthonormalize_gamma
  !--------------------------------------------------------------------------
  ! Purpose: ONE Cholesky-QR pass on T(:,1:p) in the Gamma metric (Spec §5.5).
  ! Equation:
  !   G = T^+ T = U^+ U   (DPOTRF 'U'), then T <- T U^-1 (portable right-solve).
  ! Fallback if POTRF fails or cond(G) > 1e8: eigen-decompose G, drop
  !   w <= drop_tol*max(w), T <- T Q_keep / sqrt(w_keep); p decreases.
  ! Why ONE pass here: the driver always calls this twice, each time after
  !   projecting out V (§5.5 two-pass scheme). The second pass starts from
  !   cond ~ 1 and restores orthonormality to ~eps, BLAS-independently.
  ! Arguments: p is intent(inout) and may shrink. T is (npwx,*) complex.
  ! Parallelization: Gram matrix via dav_overlap_gamma (includes allreduce);
  !   Cholesky and the triangular solve are identical on every rank (local rows).
  ! Note: we avoid DTRSM/ZTRSM — OpenBLAS Neoverse ZTRSM has SIGILL on some
  !   Darwin/ARM hosts (same class of issue as DSYEVR → DSYEV).
  !==========================================================================
  SUBROUTINE dav_orthonormalize_gamma(npw, npwx, p, T)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npw, npwx
    INTEGER, INTENT(INOUT) :: p
    COMPLEX(dp), INTENT(INOUT) :: T(npwx, *)
    REAL(dp), ALLOCATABLE :: G(:,:), U(:,:), w(:), Q(:,:)
    COMPLEX(dp), ALLOCATABLE :: Tnew(:,:)
    INTEGER :: info, i, nkeep, j, k
    REAL(dp) :: wmax, scale
    LOGICAL :: use_chol

    IF (p <= 0) RETURN
    ALLOCATE(G(p, p))
    CALL dav_overlap_gamma(npw, npwx, p, T, p, T, G, p)
    ! Symmetrise away round-off asymmetry.
    G = 0.5_dp * (G + TRANSPOSE(G))

    ALLOCATE(w(p))
    CALL eigenvals_sym(p, G, w)
    wmax = MAXVAL(w)
    use_chol = (w(1) > 0.0_dp) .AND. (wmax / MAX(w(1), TINY(1.0_dp)) < cond_max_cholqr)

    IF (use_chol) THEN
      ALLOCATE(U(p, p))
      U = G
      CALL DPOTRF('U', p, U, p, info)
      IF (info == 0) THEN
        ! T <- T U^-1 : solve X U = T by portable forward substitution
        ! (equiv. to DTRSM on the real view; avoids OpenBLAS Z/DTRSM SIGILL).
        DO j = 1, p
          DO k = 1, j - 1
            T(1:npw, j) = T(1:npw, j) - U(k, j) * T(1:npw, k)
          END DO
          T(1:npw, j) = T(1:npw, j) / U(j, j)
        END DO
        DEALLOCATE(U, G, w)
        RETURN
      END IF
      DEALLOCATE(U)
    END IF

    ! ---- Eigen-fallback: drop nearly dependent directions ----
    ALLOCATE(Q(p, p))
    CALL eigenvecs_sym(p, G, w, Q)
    wmax = MAXVAL(w)
    nkeep = 0
    DO i = 1, p
      IF (w(i) > drop_tol * wmax) nkeep = nkeep + 1
    END DO
    IF (nkeep == 0) THEN
      p = 0
      DEALLOCATE(G, w, Q)
      RETURN
    END IF
    ALLOCATE(Tnew(npwx, nkeep))
    Tnew = (0.0_dp, 0.0_dp)
    j = 0
    DO i = 1, p
      IF (w(i) > drop_tol * wmax) THEN
        j = j + 1
        scale = 1.0_dp / SQRT(w(i))
        DO k = 1, p
          Tnew(1:npw, j) = Tnew(1:npw, j) + T(1:npw, k) * (Q(k, i) * scale)
        END DO
      END IF
    END DO
    T(:, 1:nkeep) = Tnew(:, 1:nkeep)
    p = nkeep
    DEALLOCATE(Tnew, G, w, Q)
  END SUBROUTINE dav_orthonormalize_gamma

  !==========================================================================
  ! dav_orthonormalize_k
  !--------------------------------------------------------------------------
  ! Purpose: ONE Cholesky-QR pass in the full-sphere (complex) metric.
  !==========================================================================
  SUBROUTINE dav_orthonormalize_k(npw, npwx, p, T)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npw, npwx
    INTEGER, INTENT(INOUT) :: p
    COMPLEX(dp), INTENT(INOUT) :: T(npwx, *)
    COMPLEX(dp), ALLOCATABLE :: G(:,:), U(:,:), Q(:,:), Tnew(:,:)
    REAL(dp), ALLOCATABLE :: w(:)
    INTEGER :: info, i, nkeep, j, k
    REAL(dp) :: wmax
    LOGICAL :: use_chol
    COMPLEX(dp) :: zone, zzero

    zone = (1.0_dp, 0.0_dp)
    zzero = (0.0_dp, 0.0_dp)
    IF (p <= 0) RETURN
    ALLOCATE(G(p, p))
    CALL dav_overlap_k(npw, npwx, p, T, p, T, G, p)
    G = 0.5_dp * (G + CONJG(TRANSPOSE(G)))

    ALLOCATE(w(p))
    CALL eigenvals_herm(p, G, w)
    wmax = MAXVAL(w)
    use_chol = (w(1) > 0.0_dp) .AND. (wmax / MAX(w(1), TINY(1.0_dp)) < cond_max_cholqr)

    IF (use_chol) THEN
      ALLOCATE(U(p, p))
      U = G
      CALL ZPOTRF('U', p, U, p, info)
      IF (info == 0) THEN
        ! T <- T U^-1 (portable; avoids OpenBLAS ZTRSM Neoverse SIGILL).
        DO j = 1, p
          DO k = 1, j - 1
            T(1:npw, j) = T(1:npw, j) - U(k, j) * T(1:npw, k)
          END DO
          T(1:npw, j) = T(1:npw, j) / U(j, j)
        END DO
        DEALLOCATE(U, G, w)
        RETURN
      END IF
      DEALLOCATE(U)
    END IF

    ALLOCATE(Q(p, p))
    CALL eigenvecs_herm(p, G, w, Q)
    wmax = MAXVAL(w)
    nkeep = COUNT(w > drop_tol * wmax)
    IF (nkeep == 0) THEN
      p = 0
      DEALLOCATE(G, w, Q)
      RETURN
    END IF
    ALLOCATE(Tnew(npwx, nkeep))
    Tnew = zzero
    j = 0
    DO i = 1, p
      IF (w(i) > drop_tol * wmax) THEN
        j = j + 1
        CALL ZGEMM('N', 'N', npw, 1, p, CMPLX(1.0_dp/SQRT(w(i)), 0.0_dp, KIND=dp), &
             T, npwx, Q(1, i), p, zzero, Tnew(1, j), npwx)
      END IF
    END DO
    T(:, 1:nkeep) = Tnew(:, 1:nkeep)
    p = nkeep
    DEALLOCATE(Tnew, G, w, Q)
  END SUBROUTINE dav_orthonormalize_k

  !==========================================================================
  ! dav_precondition
  !--------------------------------------------------------------------------
  ! Purpose: T(:,j) = preconditioned, normalised residual R(:,j) (Spec §5.4).
  ! Modes:
  !   'safe' — P(xi) = 0.5*(1+xi+sqrt(1+(xi-1)^2)), xi=(h_diag-theta)/E0
  !   'tpa'  — Teter–Payne–Allan K(u); Ekin_j must be passed in theta_list
  !            as a second interpretation when mode='tpa': we compute Ekin
  !            from <R|kin|R>/<R|R> in the Gamma metric (driver may replace).
  ! hess is NOT used (Q10). Overall scale of T does not matter for RR.
  ! is_gamma: TRUE -> Gamma metric for the final normalisation.
  !==========================================================================
  SUBROUTINE dav_precondition(npw, p, theta_list, h_diag, kin, R, T, mode, is_gamma)
    USE cell_types, ONLY: g0_stat
    USE mympi, ONLY: MPI_GlobSumR2s
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npw, p
    REAL(dp), INTENT(IN) :: theta_list(*), h_diag(*), kin(*)
    COMPLEX(dp), INTENT(IN) :: R(npw, *)
    COMPLEX(dp), INTENT(OUT) :: T(npw, *)
    CHARACTER(LEN=*), INTENT(IN) :: mode
    LOGICAL, INTENT(IN) :: is_gamma
    INTEGER :: j, ig
    REAL(dp) :: xi, Pval, ekin, u, Ku, nrm, G(1, 1)
    COMPLEX(dp) :: col(MAX(npw, 1), 1)
    CHARACTER(LEN=8) :: m

    m = ADJUSTL(mode)
    DO j = 1, p
      IF (m(1:3) == 'tpa' .OR. m(1:3) == 'TPA') THEN
        IF (is_gamma) THEN
          CALL dav_overlap_gamma(npw, npw, 1, R(1, j), 1, R(1, j), G, 1)
          nrm = G(1, 1)
          DO ig = 1, npw
            col(ig, 1) = kin(ig) * R(ig, j)
          END DO
          CALL dav_overlap_gamma(npw, npw, 1, R(1, j), 1, col, G, 1)
          ekin = G(1, 1) / MAX(nrm, TINY(1.0_dp))
        ELSE
          ekin = 0.0_dp
          nrm = 0.0_dp
          DO ig = 1, npw
            nrm = nrm + REAL(CONJG(R(ig, j)) * R(ig, j), dp)
            ekin = ekin + kin(ig) * REAL(CONJG(R(ig, j)) * R(ig, j), dp)
          END DO
          CALL MPI_GlobSumR2s(nrm)
          CALL MPI_GlobSumR2s(ekin)
          ekin = ekin / MAX(nrm, TINY(1.0_dp))
        END IF
        ekin = MAX(ekin, 1.0e-10_dp)
        DO ig = 1, npw
          u = kin(ig) / (tpa_scale * ekin)
          Ku = (27.0_dp + 18.0_dp*u + 12.0_dp*u**2 + 8.0_dp*u**3) / &
               (27.0_dp + 18.0_dp*u + 12.0_dp*u**2 + 8.0_dp*u**3 + 16.0_dp*u**4)
          T(ig, j) = Ku * R(ig, j)
        END DO
      ELSE
        DO ig = 1, npw
          xi = (h_diag(ig) - theta_list(j)) / e0_precond
          Pval = 0.5_dp * (1.0_dp + xi + SQRT(1.0_dp + (xi - 1.0_dp)**2))
          T(ig, j) = R(ig, j) / Pval
        END DO
      END IF
      IF (is_gamma .AND. g0_stat) T(1, j) = CMPLX(REAL(T(1, j), dp), 0.0_dp, KIND=dp)
      IF (is_gamma) THEN
        CALL dav_overlap_gamma(npw, npw, 1, T(1, j), 1, T(1, j), G, 1)
        nrm = SQRT(MAX(G(1, 1), TINY(1.0_dp)))
      ELSE
        nrm = 0.0_dp
        DO ig = 1, npw
          nrm = nrm + REAL(CONJG(T(ig, j)) * T(ig, j), dp)
        END DO
        CALL MPI_GlobSumR2s(nrm)
        nrm = SQRT(MAX(nrm, TINY(1.0_dp)))
      END IF
      T(1:npw, j) = T(1:npw, j) / nrm
      IF (is_gamma .AND. g0_stat) T(1, j) = CMPLX(REAL(T(1, j), dp), 0.0_dp, KIND=dp)
    END DO
  END SUBROUTINE dav_precondition

  ! ---- private helpers for symmetric / Hermitian eigenproblems ------------

  SUBROUTINE eigenvals_sym(n, A, w)
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(IN) :: A(n, n)
    REAL(dp), INTENT(OUT) :: w(n)
    REAL(dp), ALLOCATABLE :: Ac(:,:), work(:)
    INTEGER :: info, lwork
    ALLOCATE(Ac(n, n))
    Ac = A
    lwork = -1
    ALLOCATE(work(1))
    CALL DSYEV('N', 'U', n, Ac, n, w, work, lwork, info)
    lwork = MAX(3*n, INT(work(1)))
    DEALLOCATE(work)
    ALLOCATE(work(lwork))
    CALL DSYEV('N', 'U', n, Ac, n, w, work, lwork, info)
    DEALLOCATE(Ac, work)
  END SUBROUTINE eigenvals_sym

  SUBROUTINE eigenvecs_sym(n, A, w, Q)
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(IN) :: A(n, n)
    REAL(dp), INTENT(OUT) :: w(n), Q(n, n)
    REAL(dp), ALLOCATABLE :: work(:)
    INTEGER :: info, lwork
    Q = A
    lwork = -1
    ALLOCATE(work(1))
    CALL DSYEV('V', 'U', n, Q, n, w, work, lwork, info)
    lwork = MAX(3*n, INT(work(1)))
    DEALLOCATE(work)
    ALLOCATE(work(lwork))
    CALL DSYEV('V', 'U', n, Q, n, w, work, lwork, info)
    DEALLOCATE(work)
  END SUBROUTINE eigenvecs_sym

  SUBROUTINE eigenvals_herm(n, A, w)
    INTEGER, INTENT(IN) :: n
    COMPLEX(dp), INTENT(IN) :: A(n, n)
    REAL(dp), INTENT(OUT) :: w(n)
    COMPLEX(dp), ALLOCATABLE :: Ac(:,:), work(:)
    REAL(dp), ALLOCATABLE :: rwork(:)
    INTEGER :: info, lwork
    ALLOCATE(Ac(n, n), rwork(3*n))
    Ac = A
    lwork = -1
    ALLOCATE(work(1))
    CALL ZHEEV('N', 'U', n, Ac, n, w, work, lwork, rwork, info)
    lwork = MAX(2*n, INT(REAL(work(1))))
    DEALLOCATE(work)
    ALLOCATE(work(lwork))
    CALL ZHEEV('N', 'U', n, Ac, n, w, work, lwork, rwork, info)
    DEALLOCATE(Ac, work, rwork)
  END SUBROUTINE eigenvals_herm

  SUBROUTINE eigenvecs_herm(n, A, w, Q)
    INTEGER, INTENT(IN) :: n
    COMPLEX(dp), INTENT(IN) :: A(n, n)
    REAL(dp), INTENT(OUT) :: w(n)
    COMPLEX(dp), INTENT(OUT) :: Q(n, n)
    COMPLEX(dp), ALLOCATABLE :: work(:)
    REAL(dp), ALLOCATABLE :: rwork(:)
    INTEGER :: info, lwork
    Q = A
    ALLOCATE(rwork(3*n))
    lwork = -1
    ALLOCATE(work(1))
    CALL ZHEEV('V', 'U', n, Q, n, w, work, lwork, rwork, info)
    lwork = MAX(2*n, INT(REAL(work(1))))
    DEALLOCATE(work)
    ALLOCATE(work(lwork))
    CALL ZHEEV('V', 'U', n, Q, n, w, work, lwork, rwork, info)
    DEALLOCATE(work, rwork)
  END SUBROUTINE eigenvecs_herm

END MODULE davidson_kernels
