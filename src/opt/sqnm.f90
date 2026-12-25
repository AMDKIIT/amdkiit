! -----------------------------------------------------------------------------
! Stabilized quasi-Newton minimizer (SQNM).
!
! Purpose
!   Next point of a minimization from the energies and gradients seen so far. It
!   knows nothing about atoms or cells and does no input or output.
!
! Method
!   1  Keep the last nhist differences of positions and gradients, normalized.
!   2  Diagonalize the overlap of the position differences and drop directions
!      with small eigenvalues. These carry mostly noise of the SCF.
!   3  Diagonalize the Hessian in the remaining space. Each curvature is made
!      safe with its residual: kappa = sqrt(lambda**2 + residual**2).
!   4  Newton step inside that space, steepest descent with step alpha outside.
!   5  alpha grows if the energy fell more than predicted (gain ratio > 1) and
!      shrinks if it fell less than half of that.
!   There is no line search: one SCF per step.
!   If the objective rose, the step is rejected and a shorter steepest-descent
!   step is taken from the last accepted point.
!
! References
!   Schaefer et al., J. Chem. Phys. 142, 034112 (2015)
!   Gubler et al., J. Comput. Phys. X 17, 100131 (2023), eq. 22
!
! Called from: cell_opt (opt).
! -----------------------------------------------------------------------------
MODULE sqnm
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: sqnm_state, sqnm_init, sqnm_step

  TYPE :: sqnm_state
    INTEGER :: n = 0                      ! number of variables
    INTEGER :: nhist_max = 10             ! longest history
    INTEGER :: nhist = 0                  ! present history
    INTEGER :: npoint = 0                 ! accepted points stored
    REAL(KIND=dp) :: alpha = 0.0_dp       ! step along the gradient
    REAL(KIND=dp) :: alpha_min = 1.0e-4_dp
    REAL(KIND=dp) :: max_move = 0.3_dp    ! largest change of one variable
    REAL(KIND=dp) :: e_old = 0.0_dp       ! energy of the last accepted point
    REAL(KIND=dp) :: gain_expected = 0.0_dp
    REAL(KIND=dp) :: eps_sub = 1.0e-4_dp  ! drop overlap eigenvalues below this fraction
    LOGICAL :: started = .FALSE.
    REAL(KIND=dp), ALLOCATABLE :: x(:,:)  ! (n, nhist_max+1) positions
    REAL(KIND=dp), ALLOCATABLE :: g(:,:)  ! (n, nhist_max+1) gradients
    REAL(KIND=dp), ALLOCATABLE :: x_acc(:) ! last accepted point
    REAL(KIND=dp), ALLOCATABLE :: g_acc(:) ! gradient at the last accepted point
    REAL(KIND=dp), ALLOCATABLE :: step(:)  ! last proposed displacement
  END TYPE sqnm_state

CONTAINS

  ! Allocates the history and sets the first step length.
  SUBROUTINE sqnm_init(s, n, alpha0, max_move)
    TYPE(sqnm_state), INTENT(INOUT) :: s
    INTEGER, INTENT(IN) :: n
    REAL(KIND=dp), INTENT(IN) :: alpha0, max_move

    IF (ALLOCATED(s%x)) DEALLOCATE(s%x, s%g, s%x_acc, s%g_acc, s%step)
    s%n = n
    s%nhist = 0
    s%npoint = 0
    s%alpha = alpha0
    s%max_move = max_move
    s%gain_expected = 0.0_dp
    s%started = .FALSE.
    s%e_old = 0.0_dp
    ALLOCATE(s%x(n, s%nhist_max + 1), s%g(n, s%nhist_max + 1))
    ALLOCATE(s%x_acc(n), s%g_acc(n), s%step(n))
    s%x = 0.0_dp
    s%g = 0.0_dp
    s%x_acc = 0.0_dp
    s%g_acc = 0.0_dp
    s%step = 0.0_dp
  END SUBROUTINE sqnm_init

  ! x(n): in the present point, out the next one. e, g(n): energy and gradient at x.
  ! accepted = .FALSE.: the energy rose, x is a shorter step from the old point.
  ! Parallelisation: every rank gets the same input. The caller broadcasts x from
  !   the ionode, so that rounding cannot make the cells of the ranks differ.
  SUBROUTINE sqnm_step(s, x, e, g, accepted)
    TYPE(sqnm_state), INTENT(INOUT) :: s
    REAL(KIND=dp), INTENT(INOUT) :: x(:)
    REAL(KIND=dp), INTENT(IN) :: e, g(:)
    LOGICAL, INTENT(OUT) :: accepted
    REAL(KIND=dp) :: rho, drop

    IF (.NOT. s%started) THEN
      s%started = .TRUE.
      accepted = .TRUE.
      CALL accept_point(s, x, e, g)
      CALL propose(s, x, g)
      RETURN
    END IF

    ! A rise of the objective rejects the trial point. The next trial is a
    ! shorter steepest-descent step from the last accepted point.
    IF (e > s%e_old + 1.0e-8_dp) THEN
      accepted = .FALSE.
      s%alpha = MAX(s%alpha_min, 0.5_dp * s%alpha)
      x = s%x_acc
      CALL propose_descent(s, x, s%g_acc)
      RETURN
    END IF

    accepted = .TRUE.
    IF (s%gain_expected > 1.0e-16_dp) THEN
      drop = s%e_old - e
      rho = drop / s%gain_expected
      IF (rho > 1.0_dp) s%alpha = s%alpha * 1.2_dp
      IF (rho < 0.5_dp) s%alpha = MAX(s%alpha_min, 0.5_dp * s%alpha)
    END IF
    CALL accept_point(s, x, e, g)
    CALL propose(s, x, g)
  END SUBROUTINE sqnm_step

  SUBROUTINE accept_point(s, x, e, g)
    TYPE(sqnm_state), INTENT(INOUT) :: s
    REAL(KIND=dp), INTENT(IN) :: x(:), e, g(:)
    INTEGER :: slot

    IF (s%npoint < s%nhist_max + 1) THEN
      s%npoint = s%npoint + 1
    ELSE
      s%x(:, 1:s%nhist_max) = s%x(:, 2:s%nhist_max + 1)
      s%g(:, 1:s%nhist_max) = s%g(:, 2:s%nhist_max + 1)
    END IF
    slot = s%npoint
    s%x(:, slot) = x
    s%g(:, slot) = g
    s%nhist = MAX(0, s%npoint - 1)
    s%x_acc = x
    s%g_acc = g
    s%e_old = e
  END SUBROUTINE accept_point

  ! Quasi-Newton step when a history exists, otherwise steepest descent.
  SUBROUTINE propose(s, x, g)
    TYPE(sqnm_state), INTENT(INOUT) :: s
    REAL(KIND=dp), INTENT(INOUT) :: x(:)
    REAL(KIND=dp), INTENT(IN) :: g(:)
    REAL(KIND=dp), ALLOCATABLE :: dir(:)
    INTEGER :: nsub

    ALLOCATE(dir(s%n))
    nsub = 0
    IF (s%nhist >= 1) CALL sqnm_direction(s, g, dir, nsub)
    IF (nsub < 1) THEN
      dir = -s%alpha * g
      nsub = 0
    END IF
    CALL take_step(s, x, g, dir, nsub)
    DEALLOCATE(dir)
  END SUBROUTINE propose

  SUBROUTINE propose_descent(s, x, g)
    TYPE(sqnm_state), INTENT(INOUT) :: s
    REAL(KIND=dp), INTENT(INOUT) :: x(:)
    REAL(KIND=dp), INTENT(IN) :: g(:)
    REAL(KIND=dp) :: dir(s%n)

    dir = -s%alpha * g
    CALL take_step(s, x, g, dir, 0)
  END SUBROUTINE propose_descent

  ! Cap the displacement, store the model decrease, and move x.
  SUBROUTINE take_step(s, x, g, dir, nsub)
    TYPE(sqnm_state), INTENT(INOUT) :: s
    REAL(KIND=dp), INTENT(INOUT) :: x(:)
    REAL(KIND=dp), INTENT(IN) :: g(:), dir(:)
    INTEGER, INTENT(IN) :: nsub
    REAL(KIND=dp) :: mx, scale, linear

    scale = 1.0_dp
    s%step = dir
    mx = MAXVAL(ABS(s%step))
    IF (mx > s%max_move .AND. mx > 0.0_dp) THEN
      scale = s%max_move / mx
      s%step = s%step * scale
    END IF
    ! Unscaled model step: quadratic decrease is -0.5 g·dir. A shorter step
    ! of length scale keeps the fraction scale*(1 - 0.5*scale) of -g·dir.
    linear = -DOT_PRODUCT(g, dir)
    s%gain_expected = MAX(0.0_dp, scale * (1.0_dp - 0.5_dp * scale) * linear)
    x = x + s%step
  END SUBROUTINE take_step

  ! Build the SQNM displacement from the stored history.
  SUBROUTINE sqnm_direction(s, g, dir, nsub)
    TYPE(sqnm_state), INTENT(IN) :: s
    REAL(KIND=dp), INTENT(IN) :: g(:)
    REAL(KIND=dp), INTENT(OUT) :: dir(:)
    INTEGER, INTENT(OUT) :: nsub
    INTEGER :: n, m, i, j, k, info, keep
    REAL(KIND=dp) :: dxn, lam_max, proj, kappa, resid
    REAL(KIND=dp), ALLOCATABLE :: dx(:,:), dg(:,:), ss(:,:), eval(:), evec(:,:)
    REAL(KIND=dp), ALLOCATABLE :: u(:,:), w(:,:), hsub(:,:), heval(:), hvec(:,:)
    REAL(KIND=dp), ALLOCATABLE :: efull(:,:), gpar(:), work(:), htmp(:)

    n = s%n
    m = s%nhist
    nsub = 0
    dir = -s%alpha * g
    ALLOCATE(dx(n, m), dg(n, m))
    keep = 0
    DO i = 1, m
      dx(:, i) = s%x(:, i + 1) - s%x(:, i)
      dg(:, i) = s%g(:, i + 1) - s%g(:, i)
      dxn = SQRT(DOT_PRODUCT(dx(:, i), dx(:, i)))
      IF (dxn <= 1.0e-14_dp) CYCLE
      keep = keep + 1
      dx(:, keep) = dx(:, i) / dxn
      dg(:, keep) = dg(:, i) / dxn
    END DO
    m = keep
    IF (m < 1) THEN
      DEALLOCATE(dx, dg)
      RETURN
    END IF

    ALLOCATE(ss(m, m), eval(m), evec(m, m), work(MAX(1, 3 * m)))
    DO j = 1, m
      DO i = 1, m
        ss(i, j) = DOT_PRODUCT(dx(:, i), dx(:, j))
      END DO
    END DO
    evec = ss
    CALL DSYEV('V', 'U', m, evec, m, eval, work, SIZE(work), info)
    IF (info /= 0) THEN
      DEALLOCATE(dx, dg, ss, eval, evec, work)
      RETURN
    END IF

    lam_max = eval(m)
    nsub = 0
    DO i = 1, m
      IF (lam_max > 0.0_dp .AND. eval(i) > s%eps_sub * lam_max) nsub = nsub + 1
    END DO
    IF (nsub < 1) THEN
      DEALLOCATE(dx, dg, ss, eval, evec, work)
      RETURN
    END IF

    ALLOCATE(u(n, nsub), w(n, nsub))
    k = 0
    DO i = 1, m
      IF (lam_max > 0.0_dp .AND. eval(i) > s%eps_sub * lam_max) THEN
        k = k + 1
        u(:, k) = 0.0_dp
        w(:, k) = 0.0_dp
        DO j = 1, m
          u(:, k) = u(:, k) + evec(j, i) * dx(:, j)
          w(:, k) = w(:, k) + evec(j, i) * dg(:, j)
        END DO
        u(:, k) = u(:, k) / SQRT(eval(i))
        w(:, k) = w(:, k) / SQRT(eval(i))
      END IF
    END DO

    ALLOCATE(hsub(nsub, nsub), heval(nsub), hvec(nsub, nsub))
    DO j = 1, nsub
      DO i = 1, nsub
        hsub(i, j) = 0.5_dp * (DOT_PRODUCT(w(:, i), u(:, j)) + DOT_PRODUCT(u(:, i), w(:, j)))
      END DO
    END DO
    hvec = hsub
    DEALLOCATE(work)
    ALLOCATE(work(MAX(1, 3 * nsub)))
    CALL DSYEV('V', 'U', nsub, hvec, nsub, heval, work, SIZE(work), info)
    IF (info /= 0) THEN
      nsub = 0
      dir = -s%alpha * g
      DEALLOCATE(dx, dg, ss, eval, evec, work, u, w, hsub, heval, hvec)
      RETURN
    END IF

    ALLOCATE(efull(n, nsub), gpar(n), htmp(n))
    DO i = 1, nsub
      efull(:, i) = 0.0_dp
      DO j = 1, nsub
        efull(:, i) = efull(:, i) + hvec(j, i) * u(:, j)
      END DO
    END DO

    gpar = 0.0_dp
    dir = 0.0_dp
    DO i = 1, nsub
      ! Residual of the subspace Hessian equation, then the safe curvature.
      htmp = -heval(i) * efull(:, i)
      DO j = 1, nsub
        htmp = htmp + hvec(j, i) * w(:, j)
      END DO
      resid = SQRT(DOT_PRODUCT(htmp, htmp))
      kappa = SQRT(heval(i) * heval(i) + resid * resid)
      IF (kappa < 1.0e-8_dp) kappa = 1.0e-8_dp
      proj = DOT_PRODUCT(g, efull(:, i))
      gpar = gpar + proj * efull(:, i)
      dir = dir - (proj / kappa) * efull(:, i)
    END DO
    dir = dir - s%alpha * (g - gpar)

    DEALLOCATE(dx, dg, ss, eval, evec, work, u, w, hsub, heval, hvec, efull, gpar, htmp)
  END SUBROUTINE sqnm_direction

END MODULE sqnm
