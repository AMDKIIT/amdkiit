! -----------------------------------------------------------------------------
! Phase 5 rewrite: original AMDKIIT implementation of the spherical Bessel
! transform on a logarithmic mesh. It replaces the former CPMD-derived
! sbt.f90 (SBT/NLOGN, Talman's LSFBTR routine) and reproduces its numerical
! conventions, so callers (atomic_basis) get the same results. Covered by the
! project's MIT License (see LICENSE at the repository root).
!
! Method: J. D. Talman, J. Comput. Phys. 29 (1978) 35 — large-k values from the
! Mellin transform of j_l; small-k values for l = 0, 1 by direct correlation on
! the log mesh (Siegman's method), for l >= 2 by the Mellin route with a
! shifted exponent. The two estimates are joined where they agree best.
! -----------------------------------------------------------------------------
MODULE spherical_bessel_transform
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: sbt_log_grid

  REAL(dp), PARAMETER :: pi = 3.14159265358979323846264338327950288_dp

CONTAINS

  ! g(k_i) = \int_0^\infty f(r) j_l(k_i r) r^2 dr with r_j = exp(rho_min + j h),
  ! k_i = exp(kappa_min + i h), i, j = 0 .. nt-1, nt = 2**n. f(1:nt) and
  ! g(1:nt) hold the values at j, i = 0 .. nt-1. disc is the summed mismatch
  ! of the small-k and large-k estimates at the join (a rough error guide).
  SUBROUTINE sbt_log_grid(f, g, l, rho_min, kappa_min, h, n, disc)
    USE mympi, ONLY: mympi_abort
    REAL(dp), INTENT(IN)  :: f(:)
    REAL(dp), INTENT(OUT) :: g(:)
    INTEGER,  INTENT(IN)  :: l, n
    REAL(dp), INTENT(IN)  :: rho_min, kappa_min, h
    REAL(dp), INTENT(OUT) :: disc

    INTEGER  :: nt, i, i_join
    REAL(dp), ALLOCATABLE :: rho(:), kappa(:), g_small(:), g_large(:)
    REAL(dp) :: mismatch, prev, cur

    nt = 2**n
    IF (SIZE(f) < nt .OR. SIZE(g) < nt) CALL mympi_abort('sbt_log_grid: f/g shorter than 2**n')
    ALLOCATE(rho(0:nt-1), kappa(0:nt-1), g_small(0:nt-1), g_large(0:nt-1))
    DO i = 0, nt-1
      rho(i)   = rho_min   + i*h
      kappa(i) = kappa_min + i*h
    ENDDO

    ! With r^2 dr = r^3 drho, g(k) k^{3/2} = \int [f r^{3/2}] [j_l(kr) (kr)^{3/2}] drho:
    ! a correlation in the log variable, done in Mellin space with s = 3/2 + it.
    g_large = mellin_branch(f(1:nt)*EXP(1.5_dp*rho), l, 1.5_dp, rho_min+kappa_min, h, nt) &
              * EXP(-1.5_dp*kappa)

    IF (l <= 1) THEN
      g_small = log_correlation(f(1:nt)*EXP(3.0_dp*rho), l, rho_min+kappa_min, h, nt)
    ELSE
      ! Same idea with weights r^{l+3/2}, k^{3/2-l}: the kernel (kr)^{3/2-l} j_l(kr)
      ! is finite as kr -> 0, so this estimate is accurate at small k.
      g_small = mellin_branch(f(1:nt)*EXP((l+1.5_dp)*rho), l, 1.5_dp-l, rho_min+kappa_min, h, nt) &
                * EXP((l-1.5_dp)*kappa)
    ENDIF

    ! Join: the first index i (>= 1) minimising |d(i-1)| + |d(i)|, d = g_small - g_large;
    ! small-k values are kept below it, large-k values from it on.
    prev   = ABS(g_small(0) - g_large(0))
    cur    = ABS(g_small(1) - g_large(1))
    disc   = prev + cur
    i_join = 1
    prev   = cur
    DO i = 2, nt-1
      cur      = ABS(g_small(i) - g_large(i))
      mismatch = prev + cur
      IF (mismatch < disc) THEN
        disc   = mismatch
        i_join = i
      ENDIF
      prev = cur
    ENDDO

    g(1:i_join)    = g_small(0:i_join-1)
    g(i_join+1:nt) = g_large(i_join:nt-1)
  END SUBROUTINE sbt_log_grid

  ! z(i) = (2/nt) Re sum_{m=0}^{nt/2-1} w_m X_m conj(M_l(s_re + i t_m)) e^{i shift t_m} e^{2 pi i m i/nt},
  ! X_m = sum_j x_j e^{2 pi i j m/nt}, t_m = 2 pi m/(h nt). This discretises
  ! (1/2pi) \int dt of the product of the Fourier transform of x and the Mellin
  ! transform of the kernel; only t >= 0 is summed and the real part taken, hence
  ! the factor 2. shift = rho_min + kappa_min aligns the r and k meshes.
  FUNCTION mellin_branch(x, l, s_re, shift, h, nt) RESULT(z)
    REAL(dp), INTENT(IN) :: x(0:), s_re, shift, h
    INTEGER,  INTENT(IN) :: l, nt
    REAL(dp) :: z(0:nt-1)

    COMPLEX(dp) :: root(0:nt-1), xm(0:nt/2-1), acc
    REAL(dp)    :: dt, t
    INTEGER     :: m, j, nh

    nh = nt/2
    dt = 2.0_dp*pi/(h*nt)
    DO j = 0, nt-1
      root(j) = CMPLX(COS(2.0_dp*pi*j/nt), SIN(2.0_dp*pi*j/nt), KIND=dp)
    ENDDO

    DO m = 0, nh-1
      acc = (0.0_dp, 0.0_dp)
      DO j = 0, nt-1
        acc = acc + x(j)*root(MOD(j*m, nt))
      ENDDO
      t = m*dt
      xm(m) = acc*CONJG(mellin_jl(l, CMPLX(s_re, t, KIND=dp))) &
              *CMPLX(COS(shift*t), SIN(shift*t), KIND=dp)
    ENDDO
    ! Half weight at both ends of the t window, as in the reference method.
    xm(0)    = 0.5_dp*xm(0)
    xm(nh-1) = 0.5_dp*xm(nh-1)

    DO j = 0, nt-1
      acc = (0.0_dp, 0.0_dp)
      DO m = 0, nh-1
        acc = acc + xm(m)*root(MOD(j*m, nt))
      ENDDO
      z(j) = 2.0_dp*REAL(acc, dp)/nt
    ENDDO
  END FUNCTION mellin_branch

  ! z(i) = h sum_{j=0}^{nt-1} a_j j_l(exp(shift + (i+j) h)): the transform as a
  ! plain quadrature in the log variable. Used for l = 0, 1, where it is accurate
  ! at small k.
  FUNCTION log_correlation(a, l, shift, h, nt) RESULT(z)
    REAL(dp), INTENT(IN) :: a(0:), shift, h
    INTEGER,  INTENT(IN) :: l, nt
    REAL(dp) :: z(0:nt-1)

    REAL(dp) :: kernel(0:2*nt-2)
    INTEGER  :: i, q

    DO q = 0, 2*nt-2
      kernel(q) = bessel_j01(l, EXP(shift + q*h))
    ENDDO
    DO i = 0, nt-1
      z(i) = h*SUM(a(0:nt-1)*kernel(i:i+nt-1))
    ENDDO
  END FUNCTION log_correlation

  REAL(dp) FUNCTION bessel_j01(l, x)
    INTEGER,  INTENT(IN) :: l
    REAL(dp), INTENT(IN) :: x
    REAL(dp) :: c
    IF (l == 0) THEN
      bessel_j01 = SIN(x)/x
    ELSEIF (x < 0.1_dp) THEN
      ! Taylor series of j_1: the closed form loses digits to cancellation here.
      c = 0.5_dp*x*x
      bessel_j01 = x/3.0_dp*(1.0_dp - c/5.0_dp + c**2/70.0_dp - c**3/1890.0_dp + c**4/83160.0_dp)
    ELSE
      bessel_j01 = (SIN(x)/x - COS(x))/x
    ENDIF
  END FUNCTION bessel_j01

  ! Mellin transform of j_l: \int_0^\infty x^{s-1} j_l(x) dx
  !   = sqrt(pi) 2^{s-2} Gamma((l+s)/2) / Gamma((l+3-s)/2),  -l < Re s < 2.
  COMPLEX(dp) FUNCTION mellin_jl(l, s)
    INTEGER,     INTENT(IN) :: l
    COMPLEX(dp), INTENT(IN) :: s
    mellin_jl = EXP(0.5_dp*LOG(pi) + (s-2.0_dp)*LOG(2.0_dp) &
                    + log_gamma_c(0.5_dp*(l+s)) - log_gamma_c(0.5_dp*(l+3.0_dp-s)))
  END FUNCTION mellin_jl

  ! log Gamma(z) for Re z > 0, up to a multiple of 2 pi i (only exp() of it is used).
  ! Shift z up with Gamma(z) = Gamma(z+k) / (z (z+1) ... (z+k-1)) until |z| >= 15,
  ! then use the Stirling series, whose truncation error there is below 1e-17.
  COMPLEX(dp) FUNCTION log_gamma_c(z)
    COMPLEX(dp), INTENT(IN) :: z
    REAL(dp), PARAMETER :: stirling(8) = [1.0_dp/12.0_dp, -1.0_dp/360.0_dp, 1.0_dp/1260.0_dp, &
         -1.0_dp/1680.0_dp, 1.0_dp/1188.0_dp, -691.0_dp/360360.0_dp, 1.0_dp/156.0_dp, &
         -3617.0_dp/122400.0_dp]
    COMPLEX(dp) :: w, shift_sum, inv_w2, series
    INTEGER :: k

    w = z
    shift_sum = (0.0_dp, 0.0_dp)
    DO WHILE (ABS(w) < 15.0_dp)
      shift_sum = shift_sum + LOG(w)
      w = w + 1.0_dp
    ENDDO

    inv_w2 = 1.0_dp/(w*w)
    series = (0.0_dp, 0.0_dp)
    DO k = 8, 1, -1
      series = series*inv_w2 + stirling(k)
    ENDDO
    log_gamma_c = (w-0.5_dp)*LOG(w) - w + 0.5_dp*LOG(2.0_dp*pi) + series/w - shift_sum
  END FUNCTION log_gamma_c

END MODULE spherical_bessel_transform
