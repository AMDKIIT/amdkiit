! -----------------------------------------------------------------------------
! Phase 3 / Davidson (Spec §6.3, §7 Algorithm 1): block Davidson drivers.
!
! Purpose
!   Solve H c_n = eps_n c_n for the lowest nb eigenpairs at fixed potential
!   (S = I, norm-conserving). Two drivers (option b — no .F90 preprocessor):
!     davidson_solve_gamma  — half-sphere Gamma, real reduced matrix
!     davidson_solve_k      — full-sphere k-point, complex Hermitian Hr
!   Step banners match Algorithm 1 / davidson_reference.py PART C.
!
! Public
!   apply_h_iface (abstract interface)
!   davidson_solve_gamma, davidson_solve_k
!   dav_timer_reset, dav_timer_report (Phase 5 §6.6)
!
! Date: 2026-11-09 (Davidson Phase 3); timers 2026-11-10 (Phase 5)
! -----------------------------------------------------------------------------
MODULE davidson_solver
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: apply_h_iface
  PUBLIC :: davidson_solve_gamma, davidson_solve_k
  PUBLIC :: dav_timer_reset, dav_timer_report

  ABSTRACT INTERFACE
    ! Fixed-potential H|psi> for nvec columns (Spec §6.1 / §6.3).
    ! psi_in, hpsi_out have shape (npwx, nvec) as seen by the driver.
    SUBROUTINE apply_h_iface(nvec, psi_in, hpsi_out)
      IMPORT :: dp
      INTEGER, INTENT(IN) :: nvec
      COMPLEX(dp), INTENT(IN)  :: psi_in(:,:)
      COMPLEX(dp), INTENT(OUT) :: hpsi_out(:,:)
    END SUBROUTINE apply_h_iface
  END INTERFACE

  REAL(dp), SAVE :: t_apply = 0.0_dp, t_gemm = 0.0_dp, t_eigh = 0.0_dp, t_orth = 0.0_dp

CONTAINS

  SUBROUTINE dav_timer_reset()
    t_apply = 0.0_dp; t_gemm = 0.0_dp; t_eigh = 0.0_dp; t_orth = 0.0_dp
  END SUBROUTINE dav_timer_reset

  SUBROUTINE dav_timer_report()
    USE parallel_env, ONLY: ionode
    IF (ionode) THEN
      WRITE(6,'(A)') '  Davidson timing split (s):'
      WRITE(6,'(A,F10.3)') '    apply_H          ', t_apply
      WRITE(6,'(A,F10.3)') '    GEMM (rotate)    ', t_gemm
      WRITE(6,'(A,F10.3)') '    small eigensolve ', t_eigh
      WRITE(6,'(A,F10.3)') '    orthonormalize   ', t_orth
    END IF
  END SUBROUTINE dav_timer_report

  !==========================================================================
  SUBROUTINE davidson_solve_gamma(npw, npwx, nb, nocc, psi, eps, h_diag, kin, &
       ethr, ndim, it_max, precond_mode, apply_h, n_hpsi, n_notconv, n_iter, hpsi_out)
  !--------------------------------------------------------------------------
  ! Purpose: Algorithm 1 at Gamma (half-sphere). See Spec §7.
  ! Arguments: as Spec §6.3; n_iter = Davidson outer iterations; hpsi_out optional.
  ! Parallelization: only dav_overlap (allreduce) and dav_small_eigh (bcast).
  !==========================================================================
    USE cell_types, ONLY: g0_stat
    USE parallel_env, ONLY: ionode
    USE davidson_kernels
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npw, npwx, nb, nocc, ndim, it_max
    COMPLEX(dp), INTENT(INOUT) :: psi(npwx, nb)
    REAL(dp), INTENT(OUT) :: eps(nb)
    REAL(dp), INTENT(IN) :: h_diag(npw), kin(npw), ethr
    CHARACTER(LEN=*), INTENT(IN) :: precond_mode
    PROCEDURE(apply_h_iface) :: apply_h
    INTEGER, INTENT(OUT) :: n_hpsi, n_notconv, n_iter
    COMPLEX(dp), INTENT(OUT), OPTIONAL :: hpsi_out(npwx, nb)

    INTEGER :: mmax, m, p, it, j, n, pass
    INTEGER :: L(nb)
    LOGICAL :: conv(nb)
    REAL(dp) :: thr(nb), theta(nb), theta_old(nb), theta_L(nb)
    REAL(dp), ALLOCATABLE :: Hr(:,:), Y(:,:), Stmp(:,:)
    COMPLEX(dp), ALLOCATABLE :: V(:,:), HV(:,:), X(:,:), R(:,:), T(:,:), HT(:,:), tmp(:,:)
    REAL(dp) :: mem_mb, tc0, tc1
    LOGICAL, SAVE :: first_call = .TRUE.

    !--------------------------------------------------------------------------
    ! Algorithm 1, step 1: subspace capacity
    !--------------------------------------------------------------------------
  CALL tm_start(TM_DAV_SOLVER)   ! timing
    mmax = ndim * nb
    m = nb

    IF (first_call .AND. ionode) THEN
      ! (1 + 2*ndim)*nb*npwx complex + ~4*(npwx*nb) work blocks
      mem_mb = (REAL(1 + 2*ndim, dp) * nb * npwx * 16.0_dp + &
                4.0_dp * npwx * nb * 16.0_dp + &
                REAL(mmax, dp)**2 * 8.0_dp) / (1024.0_dp**2)
      WRITE(6,'(A,F10.3,A)') 'Davidson Gamma: estimated work-array memory =', mem_mb, ' MiB'
      first_call = .FALSE.
    END IF

    ALLOCATE(V(npwx, mmax), HV(npwx, mmax), Hr(mmax, mmax), Y(mmax, nb))
    ALLOCATE(X(npwx, nb), R(npwx, nb), T(npwx, nb), HT(npwx, nb), tmp(npwx, nb))
    V = (0.0_dp, 0.0_dp); HV = (0.0_dp, 0.0_dp); Hr = 0.0_dp; Y = 0.0_dp

    DO n = 1, nb
      IF (n <= nocc) THEN
        thr(n) = ethr
      ELSE
        thr(n) = MAX(5.0_dp * ethr, 1.0e-5_dp)
      END IF
    END DO

    !--------------------------------------------------------------------------
    ! Algorithm 1, step 2: orthonormalize starting block (two Cholesky-QR)
    !--------------------------------------------------------------------------
    V(:, 1:m) = psi(:, 1:nb)
    p = m
    CALL tm_start(TM_DAV_ORTH)   ! timing
    tc0 = tm_wtime()
    CALL dav_orthonormalize_gamma(npw, npwx, p, V)
    IF (p /= nb) THEN
      WRITE(6,*) 'davidson_solve_gamma: starting vectors linearly dependent, p=', p
      STOP
    END IF
    p = m
    CALL dav_orthonormalize_gamma(npw, npwx, p, V)
    tc1 = tm_wtime(); t_orth = t_orth + (tc1 - tc0)
    CALL tm_stop(TM_DAV_ORTH)   ! timing
    IF (p /= nb) THEN
      WRITE(6,*) 'davidson_solve_gamma: start orth pass-2 dropped columns, p=', p
      STOP
    END IF
    IF (g0_stat) V(1, 1:m) = CMPLX(REAL(V(1, 1:m), dp), 0.0_dp, KIND=dp)

    !--------------------------------------------------------------------------
    ! Algorithm 1, step 3: H on the starting block
    !--------------------------------------------------------------------------
    CALL tm_start(TM_DAV_APPLY)   ! timing
    tc0 = tm_wtime()
    CALL apply_h(m, V(:, 1:m), HV(:, 1:m))
    tc1 = tm_wtime(); t_apply = t_apply + (tc1 - tc0)
    CALL tm_stop(TM_DAV_APPLY)   ! timing
    n_hpsi = m

    !--------------------------------------------------------------------------
    ! Algorithm 1, step 4: reduced matrix Hr = V^+ HV
    !--------------------------------------------------------------------------
    CALL dav_overlap_gamma(npw, npwx, m, V, m, HV, Hr, mmax)
    Hr(1:m, 1:m) = 0.5_dp * (Hr(1:m, 1:m) + TRANSPOSE(Hr(1:m, 1:m)))

    !--------------------------------------------------------------------------
    ! Algorithm 1, step 5: small eigenproblem
    !--------------------------------------------------------------------------
    CALL tm_start(TM_DAV_EIGH)   ! timing
    tc0 = tm_wtime()
    CALL dav_small_eigh_gamma(m, Hr, mmax, nb, theta, Y, mmax)
    tc1 = tm_wtime(); t_eigh = t_eigh + (tc1 - tc0)
    CALL tm_stop(TM_DAV_EIGH)   ! timing

    !--------------------------------------------------------------------------
    ! Algorithm 1, step 6
    !--------------------------------------------------------------------------
    theta_old = theta
    conv = .FALSE.
    it = 0

    DO it = 1, it_max
      !------------------------------------------------------------------------
      ! Algorithm 1, step 8: unconverged set L
      !------------------------------------------------------------------------
      p = 0
      DO n = 1, nb
        IF (.NOT. conv(n)) THEN
          p = p + 1
          L(p) = n
        END IF
      END DO
      IF (p == 0) EXIT

      !------------------------------------------------------------------------
      ! Algorithm 1, step 9: residuals R = HV Y_L - theta_L * V Y_L
      !------------------------------------------------------------------------
      CALL tm_start(TM_DAV_GEMM)   ! timing
      tc0 = tm_wtime()
      DO j = 1, p
        n = L(j)
        CALL dav_rotate_gamma(npw, npwx, m, V, Y(1, n), mmax, 1, 1.0_dp, 0.0_dp, X(1, j))
        CALL dav_rotate_gamma(npw, npwx, m, HV, Y(1, n), mmax, 1, 1.0_dp, 0.0_dp, R(1, j))
        R(1:npw, j) = R(1:npw, j) - theta(n) * X(1:npw, j)
        theta_L(j) = theta(n)
      END DO
      tc1 = tm_wtime(); t_gemm = t_gemm + (tc1 - tc0)
      CALL tm_stop(TM_DAV_GEMM)   ! timing

      !------------------------------------------------------------------------
      ! Algorithm 1, steps 10–13: preconditioned normalised corrections
      !------------------------------------------------------------------------
      CALL dav_precondition(npw, p, theta_L, h_diag, kin, R, T, precond_mode, .TRUE.)

      !------------------------------------------------------------------------
      ! Algorithm 1, steps 14–17: restart if subspace would overflow
      !------------------------------------------------------------------------
      IF (m + p > mmax) THEN
        CALL tm_start(TM_DAV_GEMM)   ! timing
        tc0 = tm_wtime()
        CALL dav_rotate_gamma(npw, npwx, m, V, Y, mmax, nb, 1.0_dp, 0.0_dp, tmp)
        V(:, 1:nb) = tmp(:, 1:nb)
        CALL dav_rotate_gamma(npw, npwx, m, HV, Y, mmax, nb, 1.0_dp, 0.0_dp, tmp)
        HV(:, 1:nb) = tmp(:, 1:nb)
        tc1 = tm_wtime(); t_gemm = t_gemm + (tc1 - tc0)
        CALL tm_stop(TM_DAV_GEMM)   ! timing
        Hr = 0.0_dp
        DO n = 1, nb
          Hr(n, n) = theta(n)
        END DO
        Y = 0.0_dp
        DO n = 1, nb
          Y(n, n) = 1.0_dp
        END DO
        m = nb
      END IF

      !------------------------------------------------------------------------
      ! Algorithm 1, steps 18–19: TWO passes of (projection + Cholesky-QR)
      !------------------------------------------------------------------------
      CALL tm_start(TM_DAV_ORTH)   ! timing
      tc0 = tm_wtime()
      DO pass = 1, 2
        ALLOCATE(Stmp(m, p))
        CALL dav_overlap_gamma(npw, npwx, m, V, p, T, Stmp, m)
        CALL dav_rotate_gamma(npw, npwx, m, V, Stmp, m, p, -1.0_dp, 1.0_dp, T)
        DEALLOCATE(Stmp)
        CALL dav_orthonormalize_gamma(npw, npwx, p, T)
        IF (p == 0) EXIT
      END DO
      tc1 = tm_wtime(); t_orth = t_orth + (tc1 - tc0)
      CALL tm_stop(TM_DAV_ORTH)   ! timing
      IF (p == 0) EXIT
      IF (g0_stat) T(1, 1:p) = CMPLX(REAL(T(1, 1:p), dp), 0.0_dp, KIND=dp)

      !------------------------------------------------------------------------
      ! Algorithm 1, step 20: apply H to the new block
      !------------------------------------------------------------------------
      CALL tm_start(TM_DAV_APPLY)   ! timing
      tc0 = tm_wtime()
      CALL apply_h(p, T(:, 1:p), HT(:, 1:p))
      tc1 = tm_wtime(); t_apply = t_apply + (tc1 - tc0)
      CALL tm_stop(TM_DAV_APPLY)   ! timing
      n_hpsi = n_hpsi + p

      !------------------------------------------------------------------------
      ! Algorithm 1, step 21: append to the search space
      !------------------------------------------------------------------------
      V(:, m+1:m+p) = T(:, 1:p)
      HV(:, m+1:m+p) = HT(:, 1:p)

      !------------------------------------------------------------------------
      ! Algorithm 1, step 22: new columns of Hr + Hermitian fill
      !------------------------------------------------------------------------
      ALLOCATE(Stmp(m+p, p))
      CALL dav_overlap_gamma(npw, npwx, m+p, V, p, HT, Stmp, m+p)
      Hr(1:m+p, m+1:m+p) = Stmp(1:m+p, 1:p)
      DEALLOCATE(Stmp)
      Hr(m+1:m+p, m+1:m+p) = 0.5_dp * (Hr(m+1:m+p, m+1:m+p) + &
           TRANSPOSE(Hr(m+1:m+p, m+1:m+p)))
      Hr(m+1:m+p, 1:m) = TRANSPOSE(Hr(1:m, m+1:m+p))

      !------------------------------------------------------------------------
      ! Algorithm 1, step 23
      !------------------------------------------------------------------------
      m = m + p

      !------------------------------------------------------------------------
      ! Algorithm 1, step 24: Rayleigh–Ritz
      !------------------------------------------------------------------------
      CALL tm_start(TM_DAV_EIGH)   ! timing
      tc0 = tm_wtime()
      CALL dav_small_eigh_gamma(m, Hr, mmax, nb, theta, Y, mmax)
      tc1 = tm_wtime(); t_eigh = t_eigh + (tc1 - tc0)
      CALL tm_stop(TM_DAV_EIGH)   ! timing

      !------------------------------------------------------------------------
      ! Algorithm 1, step 25: convergence on eigenvalue change
      !------------------------------------------------------------------------
      DO n = 1, nb
        conv(n) = (ABS(theta(n) - theta_old(n)) < thr(n))
      END DO
      theta_old = theta

      !------------------------------------------------------------------------
      ! Algorithm 1, step 26
      !------------------------------------------------------------------------
      IF (ALL(conv)) EXIT
    END DO

    !--------------------------------------------------------------------------
    ! Algorithm 1, step 29: final Ritz vectors
    !--------------------------------------------------------------------------
    CALL dav_rotate_gamma(npw, npwx, m, V, Y, mmax, nb, 1.0_dp, 0.0_dp, psi)
    IF (g0_stat) psi(1, :) = CMPLX(REAL(psi(1, :), dp), 0.0_dp, KIND=dp)
    eps = theta
    IF (PRESENT(hpsi_out)) THEN
      CALL dav_rotate_gamma(npw, npwx, m, HV, Y, mmax, nb, 1.0_dp, 0.0_dp, hpsi_out)
      IF (g0_stat) hpsi_out(1, :) = CMPLX(REAL(hpsi_out(1, :), dp), 0.0_dp, KIND=dp)
    END IF
    n_notconv = COUNT(.NOT. conv)
    n_iter = MIN(it, it_max)

    DEALLOCATE(V, HV, Hr, Y, X, R, T, HT, tmp)
  CALL tm_stop(TM_DAV_SOLVER)   ! timing
  END SUBROUTINE davidson_solve_gamma

  !==========================================================================
  SUBROUTINE davidson_solve_k(npw, npwx, nb, nocc, psi, eps, h_diag, kin, &
       ethr, ndim, it_max, precond_mode, apply_h, n_hpsi, n_notconv, n_iter, hpsi_out)
  !--------------------------------------------------------------------------
  ! Purpose: Algorithm 1 at a general k-point (full sphere, complex Hr).
  ! Structure and step banners identical to davidson_solve_gamma (option b).
  !==========================================================================
    USE parallel_env, ONLY: ionode
    USE davidson_kernels
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npw, npwx, nb, nocc, ndim, it_max
    COMPLEX(dp), INTENT(INOUT) :: psi(npwx, nb)
    REAL(dp), INTENT(OUT) :: eps(nb)
    REAL(dp), INTENT(IN) :: h_diag(npw), kin(npw), ethr
    CHARACTER(LEN=*), INTENT(IN) :: precond_mode
    PROCEDURE(apply_h_iface) :: apply_h
    INTEGER, INTENT(OUT) :: n_hpsi, n_notconv, n_iter
    COMPLEX(dp), INTENT(OUT), OPTIONAL :: hpsi_out(npwx, nb)

    INTEGER :: mmax, m, p, it, j, n, pass
    INTEGER :: L(nb)
    LOGICAL :: conv(nb)
    REAL(dp) :: thr(nb), theta(nb), theta_old(nb), theta_L(nb)
    COMPLEX(dp), ALLOCATABLE :: Hr(:,:), Y(:,:), Stmp(:,:)
    COMPLEX(dp), ALLOCATABLE :: V(:,:), HV(:,:), X(:,:), R(:,:), T(:,:), HT(:,:), tmp(:,:)
    COMPLEX(dp) :: zone, zzero, zmone
    REAL(dp) :: mem_mb
    LOGICAL, SAVE :: first_call = .TRUE.

  CALL tm_start(TM_DAV_SOLVER)   ! timing
    zone = (1.0_dp, 0.0_dp)
    zzero = (0.0_dp, 0.0_dp)
    zmone = (-1.0_dp, 0.0_dp)

    mmax = ndim * nb
    m = nb

    IF (first_call .AND. ionode) THEN
      mem_mb = (REAL(1 + 2*ndim, dp) * nb * npwx * 16.0_dp + &
                4.0_dp * npwx * nb * 16.0_dp + &
                REAL(mmax, dp)**2 * 16.0_dp) / (1024.0_dp**2)
      WRITE(6,'(A,F10.3,A)') 'Davidson k-point: estimated work-array memory =', mem_mb, ' MiB'
      first_call = .FALSE.
    END IF

    ALLOCATE(V(npwx, mmax), HV(npwx, mmax), Hr(mmax, mmax), Y(mmax, nb))
    ALLOCATE(X(npwx, nb), R(npwx, nb), T(npwx, nb), HT(npwx, nb), tmp(npwx, nb))
    V = zzero; HV = zzero; Hr = zzero; Y = zzero

    DO n = 1, nb
      IF (n <= nocc) THEN
        thr(n) = ethr
      ELSE
        thr(n) = MAX(5.0_dp * ethr, 1.0e-5_dp)
      END IF
    END DO

    ! Step 2
    V(:, 1:m) = psi(:, 1:nb)
    p = m
    CALL dav_orthonormalize_k(npw, npwx, p, V)
    IF (p /= nb) STOP 'davidson_solve_k: start vectors dependent (pass 1)'
    p = m
    CALL dav_orthonormalize_k(npw, npwx, p, V)
    IF (p /= nb) STOP 'davidson_solve_k: start vectors dependent (pass 2)'

    ! Step 3
    CALL apply_h(m, V(:, 1:m), HV(:, 1:m))
    n_hpsi = m

    ! Step 4
    CALL dav_overlap_k(npw, npwx, m, V, m, HV, Hr, mmax)
    Hr(1:m, 1:m) = 0.5_dp * (Hr(1:m, 1:m) + CONJG(TRANSPOSE(Hr(1:m, 1:m))))

    ! Step 5
    CALL dav_small_eigh_k(m, Hr, mmax, nb, theta, Y, mmax)

    ! Step 6
    theta_old = theta
    conv = .FALSE.
    it = 0

    DO it = 1, it_max
      ! Step 8
      p = 0
      DO n = 1, nb
        IF (.NOT. conv(n)) THEN
          p = p + 1
          L(p) = n
        END IF
      END DO
      IF (p == 0) EXIT

      ! Step 9
      DO j = 1, p
        n = L(j)
        CALL dav_rotate_k(npw, npwx, m, V, Y(1, n), mmax, 1, zone, zzero, X(1, j))
        CALL dav_rotate_k(npw, npwx, m, HV, Y(1, n), mmax, 1, zone, zzero, R(1, j))
        R(1:npw, j) = R(1:npw, j) - theta(n) * X(1:npw, j)
        theta_L(j) = theta(n)
      END DO

      ! Steps 10–13
      CALL dav_precondition(npw, p, theta_L, h_diag, kin, R, T, precond_mode, .FALSE.)

      ! Steps 14–17 restart
      IF (m + p > mmax) THEN
        CALL dav_rotate_k(npw, npwx, m, V, Y, mmax, nb, zone, zzero, tmp)
        V(:, 1:nb) = tmp(:, 1:nb)
        CALL dav_rotate_k(npw, npwx, m, HV, Y, mmax, nb, zone, zzero, tmp)
        HV(:, 1:nb) = tmp(:, 1:nb)
        Hr = zzero
        DO n = 1, nb
          Hr(n, n) = CMPLX(theta(n), 0.0_dp, KIND=dp)
        END DO
        Y = zzero
        DO n = 1, nb
          Y(n, n) = zone
        END DO
        m = nb
      END IF

      ! Steps 18–19 two passes
      DO pass = 1, 2
        ALLOCATE(Stmp(m, p))
        CALL dav_overlap_k(npw, npwx, m, V, p, T, Stmp, m)
        CALL dav_rotate_k(npw, npwx, m, V, Stmp, m, p, zmone, zone, T)
        DEALLOCATE(Stmp)
        CALL dav_orthonormalize_k(npw, npwx, p, T)
        IF (p == 0) EXIT
      END DO
      IF (p == 0) EXIT

      ! Step 20
      CALL apply_h(p, T(:, 1:p), HT(:, 1:p))
      n_hpsi = n_hpsi + p

      ! Step 21
      V(:, m+1:m+p) = T(:, 1:p)
      HV(:, m+1:m+p) = HT(:, 1:p)

      ! Step 22
      ALLOCATE(Stmp(m+p, p))
      CALL dav_overlap_k(npw, npwx, m+p, V, p, HT, Stmp, m+p)
      Hr(1:m+p, m+1:m+p) = Stmp(1:m+p, 1:p)
      DEALLOCATE(Stmp)
      Hr(m+1:m+p, m+1:m+p) = 0.5_dp * (Hr(m+1:m+p, m+1:m+p) + &
           CONJG(TRANSPOSE(Hr(m+1:m+p, m+1:m+p))))
      Hr(m+1:m+p, 1:m) = CONJG(TRANSPOSE(Hr(1:m, m+1:m+p)))

      ! Step 23
      m = m + p

      ! Step 24
      CALL dav_small_eigh_k(m, Hr, mmax, nb, theta, Y, mmax)

      ! Step 25
      DO n = 1, nb
        conv(n) = (ABS(theta(n) - theta_old(n)) < thr(n))
      END DO
      theta_old = theta

      ! Step 26
      IF (ALL(conv)) EXIT
    END DO

    ! Step 29
    CALL dav_rotate_k(npw, npwx, m, V, Y, mmax, nb, zone, zzero, psi)
    eps = theta
    IF (PRESENT(hpsi_out)) THEN
      CALL dav_rotate_k(npw, npwx, m, HV, Y, mmax, nb, zone, zzero, hpsi_out)
    END IF
    n_notconv = COUNT(.NOT. conv)
    n_iter = MIN(it, it_max)

    DEALLOCATE(V, HV, Hr, Y, X, R, T, HT, tmp)
  CALL tm_stop(TM_DAV_SOLVER)   ! timing
  END SUBROUTINE davidson_solve_k

END MODULE davidson_solver
