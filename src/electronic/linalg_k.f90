! -----------------------------------------------------------------------------
! K2 overlap, orthonormalisation and the Lagrange matrix.
!
! Purpose
!   Complex Hermitian products on the compact basis. Row count is ngk_l(ik)
!   and the leading dimension is ngkx_l. No factor 2 and no G=0 correction.
!
! Public routines
!   k_overlap, k_orthonormalize, k_lagrange
!
! Spec sections: 5.1, 5.7.
! -----------------------------------------------------------------------------
MODULE linalg_k
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: k_overlap, k_orthonormalize, k_lagrange

CONTAINS

  !==========================================================================
  ! k_overlap
  !--------------------------------------------------------------------------
  ! Purpose: S = A^H B over the active rows, summed over ranks.
  ! Equation (5.1, 5.7): S = A^H B. Implemented by dav_overlap_k
  !   (ZGEMM 'C','N' and MPI_GlobSumC2).
  ! Arguments:
  !   npw, npwx  intent(in)  row count ngk_l(ik) and leading dimension ngkx_l
  !   na, a      intent(in)  left block, complex(npwx, na)
  !   nb, b      intent(in)  right block, complex(npwx, nb)
  !   s, lds     intent(out) complex(lds, nb), lds >= na
  ! Parallelisation: the sum is inside dav_overlap_k.
  ! Spec section: 5.1, 5.7.
  !==========================================================================
  SUBROUTINE k_overlap(npw, npwx, na, a, nb, b, s, lds)
    USE davidson_kernels, ONLY: dav_overlap_k
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npw, npwx, na, nb, lds
    COMPLEX(dp), INTENT(IN) :: a(npwx, *), b(npwx, *)
    COMPLEX(dp), INTENT(OUT) :: s(lds, *)
    CALL dav_overlap_k(npw, npwx, na, a, nb, b, s, lds)
  END SUBROUTINE k_overlap

  !==========================================================================
  ! k_orthonormalize
  !--------------------------------------------------------------------------
  ! Purpose: one Cholesky orthonormalisation of a single spin block.
  ! Equation (5.7): S = C^H C, S = U^H U (ZPOTRF 'U'), C <- C * U^{-1}.
  !   The caller passes columns 1:n_el_up and then the down block when the
  !   run is open shell, the same split as ortho_gs. Columns are not dropped.
  ! Arguments:
  !   npw, npwx  intent(in)     row count and leading dimension
  !   n          intent(in)     columns in this spin block
  !   c(npwx, n) intent(inout)  overwritten by the orthonormal block
  ! Parallelisation: S is summed by k_overlap. ZPOTRF is local and identical
  !   on every rank. A failed factorisation stops every rank.
  ! Spec section: 5.7.
  !==========================================================================
  SUBROUTINE k_orthonormalize(npw, npwx, n, c)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npw, npwx, n
    COMPLEX(dp), INTENT(INOUT) :: c(npwx, n)
    COMPLEX(dp), ALLOCATABLE :: s(:, :)
    INTEGER :: info, j, k

    IF (n < 1) RETURN
  CALL tm_start(TM_K_ORTHO)   ! timing
    ALLOCATE(s(n, n))
    CALL k_overlap(npw, npwx, n, c, n, c, s, n)
    CALL ZPOTRF('U', n, s, n, info)
    IF (info /= 0) THEN
      WRITE(6, '(A,I0)') 'k_orthonormalize: ZPOTRF info=', info
      STOP
    END IF
    DO j = 1, n
      DO k = 1, j - 1
        c(1:npw, j) = c(1:npw, j) - s(k, j) * c(1:npw, k)
      END DO
      c(1:npw, j) = c(1:npw, j) / s(j, j)
    END DO
    DEALLOCATE(s)
  CALL tm_stop(TM_K_ORTHO)   ! timing
  END SUBROUTINE k_orthonormalize

  !==========================================================================
  ! k_lagrange
  !--------------------------------------------------------------------------
  ! Purpose: Lagrange matrix of one spin block.
  ! Equation (5.7): lambda = C^H (H C), summed over ranks.
  ! Arguments:
  !   npw, npwx           intent(in)
  !   n                   intent(in)   columns in the block
  !   c(npwx, n)          intent(in)   orbitals
  !   hc(npwx, n)         intent(in)   H applied to c
  !   lambda(n, n)        intent(out)  complex Hermitian matrix
  ! Parallelisation: the product is summed by k_overlap.
  ! Spec section: 5.7.
  !==========================================================================
  SUBROUTINE k_lagrange(npw, npwx, n, c, hc, lambda)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: npw, npwx, n
    COMPLEX(dp), INTENT(IN) :: c(npwx, n), hc(npwx, n)
    COMPLEX(dp), INTENT(OUT) :: lambda(n, n)
    CALL k_overlap(npw, npwx, n, c, n, hc, lambda, n)
  END SUBROUTINE k_lagrange

END MODULE linalg_k
