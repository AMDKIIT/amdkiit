! -----------------------------------------------------------------------------
! Phase 5 / Davidson (Spec §6.4): density mixing for the SCF loop.
!
! Purpose
!   Linear mixing and Pulay/DIIS on rho(G) in the Hartree metric. Optional
!   Kerker preconditioning. No existing mixer in the code (CODEBASE_MAP §f).
!
! Public
!   density_mix_reset, density_mix_step
!
! Date: 2026-11-10 (Davidson Phase 5)
! -----------------------------------------------------------------------------
MODULE density_mix
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: density_mix_reset, density_mix_step

  INTEGER :: nhist = 0, nstore = 0, ng = 0
  REAL(dp) :: alpha = 0.3_dp, q0 = 0.0_dp
  CHARACTER(LEN=8) :: mix_type = 'pulay'
  COMPLEX(dp), ALLOCATABLE :: hist_in(:,:), hist_F(:,:)

CONTAINS

  SUBROUTINE density_mix_reset(ng_in, nhist_in, alpha_in, q0_in, type_in)
    INTEGER, INTENT(IN) :: ng_in, nhist_in
    REAL(dp), INTENT(IN) :: alpha_in, q0_in
    CHARACTER(LEN=*), INTENT(IN) :: type_in
    IF (ALLOCATED(hist_in)) DEALLOCATE(hist_in, hist_F)
    ng = ng_in
    nhist = MAX(nhist_in, 1)
    alpha = alpha_in
    q0 = q0_in
    mix_type = ADJUSTL(type_in)
    nstore = 0
    ALLOCATE(hist_in(ng, nhist), hist_F(ng, nhist))
    hist_in = (0.0_dp, 0.0_dp)
    hist_F = (0.0_dp, 0.0_dp)
  END SUBROUTINE density_mix_reset

  !--------------------------------------------------------------------------
  ! Purpose: rho_next = mix(rho_in, rho_out). Overwrites rho_in with the mix.
  ! Spec §6.4: Pulay on rho(G); linear fallback; Kerker optional; G=0 fixed
  !   by the caller to preserve N_el.
  !--------------------------------------------------------------------------
  SUBROUTINE density_mix_step(rho_in, rho_out)
    USE cell_types, ONLY: g0_stat, cell_volume, twopibya2, hg
    USE constants, ONLY: fourpi
    USE mympi, ONLY: MPI_GlobSumR2s
    COMPLEX(dp), INTENT(INOUT) :: rho_in(:)
    COMPLEX(dp), INTENT(IN) :: rho_out(:)
    COMPLEX(dp), ALLOCATABLE :: F(:), rho_opt(:), F_opt(:), work(:)
    REAL(dp), ALLOCATABLE :: A(:,:), b(:), gamma(:)
    INTEGER :: i, j, n, info, ig0
    REAL(dp) :: shift, amax
    LOGICAL :: use_pulay

  CALL tm_start(TM_DENSITY_MIX)   ! timing
    ALLOCATE(F(ng), rho_opt(ng), F_opt(ng))
    F = rho_out(1:ng) - rho_in(1:ng)

    ! Push into history (ring of length nhist).
    IF (nstore < nhist) THEN
      nstore = nstore + 1
    ELSE
      DO i = 1, nhist - 1
        hist_in(:, i) = hist_in(:, i + 1)
        hist_F(:, i) = hist_F(:, i + 1)
      END DO
    END IF
    hist_in(:, nstore) = rho_in(1:ng)
    hist_F(:, nstore) = F

    use_pulay = (mix_type(1:5) == 'pulay') .AND. (nstore >= 2)
    IF (.NOT. use_pulay) THEN
      CALL linear_step(rho_in, F)
      DEALLOCATE(F, rho_opt, F_opt)
  CALL tm_stop(TM_DENSITY_MIX)   ! timing
      RETURN
    END IF

    n = nstore - 1
    ALLOCATE(A(n, n), b(n), gamma(n))
    DO j = 1, n
      DO i = 1, n
        A(i, j) = hartree_dot(hist_F(:, i + 1) - hist_F(:, i), &
                              hist_F(:, j + 1) - hist_F(:, j))
      END DO
      b(j) = hartree_dot(hist_F(:, j + 1) - hist_F(:, j), hist_F(:, nstore))
    END DO

    CALL solve_sym(n, A, b, gamma, info)
    IF (info /= 0) THEN
      ! DSYSV failed. Rebuild A and b, then a tiny diagonal shift (Spec §6.4).
      DO j = 1, n
        DO i = 1, n
          A(i, j) = hartree_dot(hist_F(:, i + 1) - hist_F(:, i), &
                                hist_F(:, j + 1) - hist_F(:, j))
        END DO
        b(j) = hartree_dot(hist_F(:, j + 1) - hist_F(:, j), hist_F(:, nstore))
      END DO
      amax = MAXVAL(ABS(A))
      shift = 1.0e-8_dp * MAX(amax, 1.0_dp)
      DO i = 1, n
        A(i, i) = A(i, i) + shift
      END DO
      CALL solve_sym(n, A, b, gamma, info)
    END IF

    IF (info /= 0) THEN
      CALL linear_step(rho_in, F)
      DEALLOCATE(F, rho_opt, F_opt, A, b, gamma)
  CALL tm_stop(TM_DENSITY_MIX)   ! timing
      RETURN
    END IF

    rho_opt = hist_in(:, nstore)
    F_opt = hist_F(:, nstore)
    DO j = 1, n
      rho_opt = rho_opt - gamma(j) * (hist_in(:, j + 1) - hist_in(:, j))
      F_opt = F_opt - gamma(j) * (hist_F(:, j + 1) - hist_F(:, j))
    END DO
    CALL apply_kerker(F_opt)
    rho_in(1:ng) = rho_opt + alpha * F_opt
    DEALLOCATE(F, rho_opt, F_opt, A, b, gamma)
  CALL tm_stop(TM_DENSITY_MIX)   ! timing
  END SUBROUTINE density_mix_step

  SUBROUTINE linear_step(rho_in, F)
    COMPLEX(dp), INTENT(INOUT) :: rho_in(:)
    COMPLEX(dp), INTENT(IN) :: F(:)
    COMPLEX(dp), ALLOCATABLE :: FK(:)
    ALLOCATE(FK(ng))
    FK = F
    CALL apply_kerker(FK)
    rho_in(1:ng) = rho_in(1:ng) + alpha * FK
    DEALLOCATE(FK)
  END SUBROUTINE linear_step

  SUBROUTINE apply_kerker(F)
    USE cell_types, ONLY: g0_stat, twopibya2, hg
    COMPLEX(dp), INTENT(INOUT) :: F(:)
    INTEGER :: ig, ig0
    REAL(dp) :: g2, kfac
    IF (q0 <= 0.0_dp) RETURN
    ig0 = 1
    IF (g0_stat) ig0 = 2
    DO ig = ig0, ng
      g2 = twopibya2 * hg(ig)
      kfac = g2 / (g2 + q0 * q0)
      F(ig) = kfac * F(ig)
    END DO
  END SUBROUTINE apply_kerker

  ! <a|b>_H = 2 * Omega * sum_{half,G≠0} 4π Re(conj(a)b) / |G|^2
  ! (twice the half-sphere ee kernel so that dE_est = ½ <Δρ|Δρ>_H).
  REAL(dp) FUNCTION hartree_dot(a, b)
    USE cell_types, ONLY: g0_stat, cell_volume, twopibya2, hg
    USE constants, ONLY: fourpi
    USE mympi, ONLY: MPI_GlobSumR2s
    COMPLEX(dp), INTENT(IN) :: a(:), b(:)
    INTEGER :: ig, ig0
    REAL(dp) :: s, g2
    s = 0.0_dp
    ig0 = 1
    IF (g0_stat) ig0 = 2
    DO ig = ig0, ng
      g2 = twopibya2 * hg(ig)
      IF (g2 < 1.0e-12_dp) CYCLE
      s = s + fourpi * REAL(CONJG(a(ig)) * b(ig), dp) / g2
    END DO
    CALL MPI_GlobSumR2s(s)
    hartree_dot = 2.0_dp * cell_volume * s
  END FUNCTION hartree_dot

  SUBROUTINE solve_sym(n, A, b, x, info)
    ! Symmetric solve gamma = A^-1 b. A and b are not modified: DSYSV overwrites
    ! both, and a workspace query can too. The upper triangle is the average of
    ! A and A^T so a round-off asymmetry does not reach the factorisation.
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(IN) :: A(n, n), b(n)
    REAL(dp), INTENT(OUT) :: x(n)
    INTEGER, INTENT(OUT) :: info
    INTEGER :: i, j, lwork
    REAL(dp), ALLOCATABLE :: Ac(:,:), bc(:), work(:)
    INTEGER, ALLOCATABLE :: ipiv(:)
    ALLOCATE(Ac(n, n), bc(n), ipiv(n))
    DO j = 1, n
      DO i = 1, j
        Ac(i, j) = 0.5_dp * (A(i, j) + A(j, i))
        Ac(j, i) = Ac(i, j)
      END DO
    END DO
    bc = b
    lwork = 64 * n
    ALLOCATE(work(lwork))
    CALL DSYSV('U', n, 1, Ac, n, ipiv, bc, n, work, lwork, info)
    IF (info == 0) THEN
      x = bc
    ELSE
      x = 0.0_dp
    END IF
    DEALLOCATE(Ac, bc, work, ipiv)
  END SUBROUTINE solve_sym

END MODULE density_mix
