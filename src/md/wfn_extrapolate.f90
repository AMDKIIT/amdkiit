! -----------------------------------------------------------------------------
! Kolafa wavefunction extrapolation for Born-Oppenheimer molecular dynamics.
!
! Purpose
!   Keep a short history of converged orbitals and, once that history is full,
!   predict the next orbitals with the always-stable predictor of Kolafa.
!   The existing electronic solver then converges the guess. The feature is
!   off unless WFN_EXTRAPOLATION is KOLAFA.
!
! Public routines
!   wfn_extrapolate_init, wfn_extrapolate_store, wfn_extrapolate_predict,
!   wfn_extrapolate_free
!
! Reference: J. Kolafa, J. Comput. Chem. 25, 335 (2004), equation (6) and Table 1.
! -----------------------------------------------------------------------------
MODULE wfn_extrapolate
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: wfn_extrapolate_init, wfn_extrapolate_store, wfn_extrapolate_predict, &
       wfn_extrapolate_free

  INTEGER :: n_hist = 0
  INTEGER :: n_level = 1
  INTEGER, ALLOCATABLE :: n_filled(:)
  REAL(dp), ALLOCATABLE :: coeff(:)
  COMPLEX(dp), ALLOCATABLE :: hist_g(:, :, :, :)
  COMPLEX(dp), ALLOCATABLE :: hist_k(:, :, :, :, :)
  COMPLEX(dp), ALLOCATABLE :: align_g(:, :)
  COMPLEX(dp), ALLOCATABLE :: pred_g(:, :)
  COMPLEX(dp), ALLOCATABLE :: align_k(:, :, :)
  COMPLEX(dp), ALLOCATABLE :: pred_k(:, :, :)
  LOGICAL :: ready = .FALSE.

CONTAINS

  !==========================================================================
  ! kolafa_coeff
  !--------------------------------------------------------------------------
  ! Purpose: predictor coefficients B_j of Kolafa Table 1.
  ! Equation (6), with n = k+1:
  !   B_j = (-1)**(j-1) * j * (4*n+2) * n*(n-1)*...*(n+2-j)
  !         / ((n+2)*(n+3)*...*(n+1+j)),  j = 1 .. k+2
  !   The product in the numerator is 1 when j = 1.
  ! Arguments:
  !   k       intent(in)   predictor length, 0..4
  !   b(:)    intent(out)  B_1 .. B_(k+2)
  !   ncoef   intent(out)  k+2
  ! Parallelisation: none.
  ! Spec section: Kolafa 2003, equation (6) and Table 1.
  !==========================================================================
  SUBROUTINE kolafa_coeff(k, b, ncoef)
    INTEGER, INTENT(IN) :: k
    REAL(dp), INTENT(OUT) :: b(:)
    INTEGER, INTENT(OUT) :: ncoef
    INTEGER :: j, m, nn
    REAL(dp) :: prod

    nn = k + 1
    ncoef = k + 2
    DO j = 1, ncoef
      prod = REAL(j, dp) * REAL(4 * nn + 2, dp)
      DO m = 0, j - 2
        prod = prod * REAL(nn - m, dp)
      END DO
      DO m = 0, j - 1
        prod = prod / REAL(nn + 2 + m, dp)
      END DO
      IF (MOD(j - 1, 2) == 1) prod = -prod
      b(j) = prod
    END DO
  END SUBROUTINE kolafa_coeff

  !==========================================================================
  ! level_index
  !--------------------------------------------------------------------------
  ! Purpose: history slot of one molecular-dynamics electronic level.
  ! Equation: LOW and the single-level solve use history 1. HIGH uses history 2.
  ! Arguments:
  !   level  intent(in)  'ONE', 'LOW' or 'HIGH'
  ! Parallelisation: none.
  ! Spec section: Kolafa predictor, separate histories for the two MTS levels.
  !==========================================================================
  INTEGER FUNCTION level_index(level)
    CHARACTER(LEN=*), INTENT(IN) :: level
    IF (TRIM(level) == 'HIGH') THEN
      level_index = MIN(2, n_level)
    ELSE
      level_index = 1
    END IF
  END FUNCTION level_index

  !==========================================================================
  ! occ_blocks
  !--------------------------------------------------------------------------
  ! Purpose: occupied column ranges that enter the history and the predictor.
  ! Equation: closed-shell minimizer uses the occupied columns. Open shell
  !   uses 1..n_el_up and n_el_up+1..n_el_up+n_el_down. Davidson uses 1..nocc.
  !   Empty bands stay out of the combination.
  ! Arguments:
  !   nblk      intent(out)  1 or 2
  !   first(2)  intent(out)  first column of each block
  !   cnt(2)    intent(out)  columns in each block
  ! Parallelisation: none.
  ! Spec section: occupied subspace of the Gamma and k orbital arrays.
  !==========================================================================
  SUBROUTINE occ_blocks(nblk, first, cnt)
    USE electronic_state, ONLY: open_shell, n_el_down, n_el_up, nspin_den, nstate, occ
    USE run_control, ONLY: dav
    USE cell_types, ONLY: gamma_point
    USE kpoint_types, ONLY: k_nempty
    INTEGER, INTENT(OUT) :: nblk, first(2), cnt(2)

    first = 1
    cnt = 0
    nblk = 1
    IF (open_shell) THEN
      nblk = 2
      first(1) = 1
      cnt(1) = n_el_up
      first(2) = n_el_up + 1
      cnt(2) = n_el_down
    ELSE IF (dav%solver == 'davidson') THEN
      cnt(1) = dav%nocc
      IF (cnt(1) <= 0) cnt(1) = COUNT(occ(1:nstate) > 1.0e-8_dp)
    ELSE IF (.NOT. gamma_point) THEN
      cnt(1) = nstate - k_nempty
    ELSE
      cnt(1) = nstate
    END IF
    IF (nspin_den < 1) RETURN
  END SUBROUTINE occ_blocks

  !==========================================================================
  ! read_mem_available
  !--------------------------------------------------------------------------
  ! Purpose: available memory in bytes, when the operating system reports it.
  ! Equation: MemAvailable in /proc/meminfo is in kB. avail = kB * 1024.
  ! Arguments:
  !   avail  intent(out)  bytes, unchanged when found is false
  !   found  intent(out)  true when MemAvailable was read
  ! Parallelisation: local to this rank.
  ! Spec section: memory check before the history allocation.
  !==========================================================================
  SUBROUTINE read_mem_available(avail, found)
    INTEGER(8), INTENT(OUT) :: avail
    LOGICAL, INTENT(OUT) :: found
    INTEGER :: unit, ios
    CHARACTER(LEN=200) :: line
    INTEGER(8) :: kb

    found = .FALSE.
    avail = -1_8
    OPEN(NEWUNIT=unit, FILE='/proc/meminfo', STATUS='OLD', ACTION='READ', IOSTAT=ios)
    IF (ios /= 0) RETURN
    DO
      READ(unit, '(A)', IOSTAT=ios) line
      IF (ios /= 0) EXIT
      IF (INDEX(line, 'MemAvailable:') == 1) THEN
        READ(line(14:), *, IOSTAT=ios) kb
        IF (ios == 0) THEN
          avail = kb * 1024_8
          found = .TRUE.
        END IF
        EXIT
      END IF
    END DO
    CLOSE(unit)
  END SUBROUTINE read_mem_available

  !==========================================================================
  ! memory_limit_override
  !--------------------------------------------------------------------------
  ! Purpose: optional debug ceiling on the memory available to the history.
  ! Equation: AMDKIIT_KOLAFA_MEMLIMIT, when set to a non-negative integer,
  !   replaces the available-memory value, in bytes.
  ! Arguments:
  !   avail  intent(inout)  bytes
  !   found  intent(inout)  set true when the environment value is used
  ! Parallelisation: every rank reads the same environment.
  ! Spec section: memory check before the history allocation.
  !==========================================================================
  SUBROUTINE memory_limit_override(avail, found)
    INTEGER(8), INTENT(INOUT) :: avail
    LOGICAL, INTENT(INOUT) :: found
    CHARACTER(LEN=64) :: text
    INTEGER :: length, status, ios
    INTEGER(8) :: value

    CALL GET_ENVIRONMENT_VARIABLE('AMDKIIT_KOLAFA_MEMLIMIT', text, length, status)
    IF (status /= 0 .OR. length <= 0) RETURN
    READ(text(1:length), *, IOSTAT=ios) value
    IF (ios /= 0 .OR. value < 0_8) RETURN
    avail = value
    found = .TRUE.
  END SUBROUTINE memory_limit_override

  !==========================================================================
  ! history_bytes
  !--------------------------------------------------------------------------
  ! Purpose: bytes requested by the history and its work arrays.
  ! Equation: 16 bytes per complex value. Gamma stores n_hist copies of
  !   (ngpw_l, nstate) per level. The k path stores n_hist copies of
  !   (ngkx_l, nstate, nkpt) per level. Two orbital work arrays and the
  !   overlap workspace are included.
  ! Arguments:
  !   need  intent(out)  bytes, INTEGER(8)
  ! Parallelisation: the count is this rank's local slice.
  ! Spec section: memory check before the history allocation.
  !==========================================================================
  SUBROUTINE history_bytes(need)
    USE cell_types, ONLY: gamma_point, ngpw_l
    USE electronic_state, ONLY: nstate
    USE kpoint_types, ONLY: ngkx_l, nkpt
    INTEGER(8), INTENT(OUT) :: need
    INTEGER(8) :: one

    IF (gamma_point) THEN
      one = INT(MAX(ngpw_l, 0), 8) * INT(MAX(nstate, 0), 8) * 16_8
    ELSE
      one = INT(MAX(ngkx_l, 0), 8) * INT(MAX(nstate, 0), 8) * INT(MAX(nkpt, 0), 8) * 16_8
    END IF
    need = one * INT(n_hist, 8) * INT(n_level, 8)
    need = need + 2_8 * one
    need = need + INT(MAX(nstate, 1), 8) * INT(MAX(nstate, 1), 8) * 16_8 * 8_8
  END SUBROUTINE history_bytes

  !==========================================================================
  ! stop_no_memory
  !--------------------------------------------------------------------------
  ! Purpose: stop every rank when the history cannot be allocated.
  ! Equation: the failure flag is reduced first, so every rank stops together.
  ! Arguments:
  !   need       intent(in)  requested bytes
  !   avail      intent(in)  available bytes, or -1 when unknown
  !   fail_rank  intent(in)  1-based rank that failed
  ! Parallelisation: called on every rank after the reduction.
  ! Spec section: memory check before the history allocation.
  !==========================================================================
  SUBROUTINE stop_no_memory(need, avail, fail_rank)
    USE parallel_env, ONLY: ionode
    USE run_control, ONLY: kolafa_k
    INTEGER(8), INTENT(IN) :: need, avail
    INTEGER, INTENT(IN) :: fail_rank

    IF (ionode) THEN
      WRITE(6, '(A)') 'KOLAFA: insufficient memory for wavefunction history'
      WRITE(6, '(A,I0)') '  required bytes = ', need
      WRITE(6, '(A,I0)') '  available bytes = ', avail
      WRITE(6, '(A,I0)') '  KOLAFA_K = ', kolafa_k
      WRITE(6, '(A,I0)') '  history length = ', n_hist
      WRITE(6, '(A,I0)') '  failed rank = ', fail_rank
    END IF
    STOP
  END SUBROUTINE stop_no_memory

  !==========================================================================
  ! reduce_failure
  !--------------------------------------------------------------------------
  ! Purpose: agree across ranks that the history allocation failed.
  ! Equation: failed_any is the sum of the local flags. fail_rank is the
  !   smallest 1-based rank whose flag is set.
  ! Arguments:
  !   failed     intent(inout)  local failure, replaced by the global result
  !   fail_rank  intent(out)    smallest failing rank, or 0
  ! Parallelisation: MPI_GlobSumI2s and MPI_GlobMaxR2s on the CP group.
  ! Spec section: memory check before the history allocation.
  !==========================================================================
  SUBROUTINE reduce_failure(failed, fail_rank)
    USE mympi, ONLY: MPI_GlobSumI2s, MPI_GlobMaxR2s
    USE parallel_env, ONLY: icpu
    LOGICAL, INTENT(INOUT) :: failed
    INTEGER, INTENT(OUT) :: fail_rank
    INTEGER :: flag
    REAL(dp) :: score

    flag = 0
    IF (failed) flag = 1
    CALL MPI_GlobSumI2s(flag)
    score = -1.0e30_dp
    IF (failed) score = -REAL(icpu, dp)
    CALL MPI_GlobMaxR2s(score)
    failed = flag > 0
    fail_rank = 0
    IF (failed) fail_rank = NINT(-score)
  END SUBROUTINE reduce_failure

  !==========================================================================
  ! wfn_extrapolate_init
  !--------------------------------------------------------------------------
  ! Purpose: allocate the orbital history when Kolafa extrapolation is on.
  ! Equation: history length is KOLAFA_K+2. Memory is checked before the
  !   allocation. Insufficient memory stops the run.
  ! Arguments: none.
  ! Parallelisation: each rank allocates its own slice. A failure on any
  !   rank stops every rank.
  ! Spec section: Kolafa equation (6); memory check before allocation.
  !==========================================================================
  SUBROUTINE wfn_extrapolate_init()
    USE run_control, ONLY: kolafa_k, kolafa_on, use_mts
    USE cell_types, ONLY: gamma_point, ngpw_l
    USE electronic_state, ONLY: nstate
    USE kpoint_types, ONLY: ngkx_l, nkpt
    USE parallel_env, ONLY: ionode
    INTEGER :: ncoef, ierr, fail_rank
    INTEGER(8) :: need, avail, margin
    LOGICAL :: found, failed, limited

    ready = .FALSE.
    IF (.NOT. kolafa_on) RETURN

    n_hist = kolafa_k + 2
    n_level = 1
    IF (use_mts) n_level = 2
    CALL history_bytes(need)
    avail = -1_8
    found = .FALSE.
    CALL read_mem_available(avail, found)
    limited = .FALSE.
    CALL memory_limit_override(avail, limited)
    IF (limited) found = .TRUE.

    failed = .FALSE.
    IF (found) THEN
      IF (limited) THEN
        IF (need > avail) failed = .TRUE.
      ELSE
        margin = MAX(8_8 * 1024_8 * 1024_8, need / 20_8)
        IF (avail < need + margin) failed = .TRUE.
      END IF
    END IF
    CALL reduce_failure(failed, fail_rank)
    IF (failed) CALL stop_no_memory(need, avail, fail_rank)

    ALLOCATE(n_filled(n_level), coeff(n_hist), STAT=ierr)
    IF (ierr /= 0) failed = .TRUE.
    IF (.NOT. failed) THEN
      n_filled = 0
      CALL kolafa_coeff(kolafa_k, coeff, ncoef)
    END IF

    IF (.NOT. failed .AND. gamma_point) THEN
      ALLOCATE(hist_g(ngpw_l, nstate, n_hist, n_level), STAT=ierr)
      IF (ierr /= 0) failed = .TRUE.
      IF (.NOT. failed) THEN
        ALLOCATE(align_g(ngpw_l, nstate), pred_g(ngpw_l, nstate), STAT=ierr)
        IF (ierr /= 0) failed = .TRUE.
      END IF
      IF (.NOT. failed) THEN
        hist_g = (0.0_dp, 0.0_dp)
        align_g = (0.0_dp, 0.0_dp)
        pred_g = (0.0_dp, 0.0_dp)
      END IF
    ELSE IF (.NOT. failed) THEN
      ALLOCATE(hist_k(ngkx_l, nstate, nkpt, n_hist, n_level), STAT=ierr)
      IF (ierr /= 0) failed = .TRUE.
      IF (.NOT. failed) THEN
        ALLOCATE(align_k(ngkx_l, nstate, nkpt), pred_k(ngkx_l, nstate, nkpt), STAT=ierr)
        IF (ierr /= 0) failed = .TRUE.
      END IF
      IF (.NOT. failed) THEN
        hist_k = (0.0_dp, 0.0_dp)
        align_k = (0.0_dp, 0.0_dp)
        pred_k = (0.0_dp, 0.0_dp)
      END IF
    END IF

    CALL reduce_failure(failed, fail_rank)
    IF (failed) CALL stop_no_memory(need, avail, fail_rank)

    ready = .TRUE.
    IF (ionode) THEN
      WRITE(6, '(A)') 'WFN_EXTRAPOLATION = KOLAFA'
      WRITE(6, '(A,I0)') 'KOLAFA_K = ', kolafa_k
      WRITE(6, '(A,I0)') 'KOLAFA history length = ', n_hist
      WRITE(6, '(A,I0)') 'KOLAFA history bytes = ', need
      WRITE(6, '(A)', ADVANCE='NO') 'KOLAFA B ='
      DO ierr = 1, n_hist
        WRITE(6, '(1X,F16.12)', ADVANCE='NO') coeff(ierr)
      END DO
      WRITE(6, *)
    END IF
  END SUBROUTINE wfn_extrapolate_init

  !==========================================================================
  ! wfn_extrapolate_free
  !--------------------------------------------------------------------------
  ! Purpose: release the orbital history.
  ! Equation: none.
  ! Arguments: none.
  ! Parallelisation: local.
  ! Spec section: Kolafa predictor history.
  !==========================================================================
  SUBROUTINE wfn_extrapolate_free()
    IF (ALLOCATED(n_filled)) DEALLOCATE(n_filled)
    IF (ALLOCATED(coeff)) DEALLOCATE(coeff)
    IF (ALLOCATED(hist_g)) DEALLOCATE(hist_g)
    IF (ALLOCATED(hist_k)) DEALLOCATE(hist_k)
    IF (ALLOCATED(align_g)) DEALLOCATE(align_g)
    IF (ALLOCATED(pred_g)) DEALLOCATE(pred_g)
    IF (ALLOCATED(align_k)) DEALLOCATE(align_k)
    IF (ALLOCATED(pred_k)) DEALLOCATE(pred_k)
    ready = .FALSE.
    n_hist = 0
  END SUBROUTINE wfn_extrapolate_free

  !==========================================================================
  ! gamma_overlap
  !--------------------------------------------------------------------------
  ! Purpose: real overlap of two Gamma orbital blocks.
  ! Equation: <a|b> = 2*Re(sum_half conj(a) b) - a(0)*b(0). The G=0 term
  !   is subtracted only on the rank that owns G=0. The result is summed.
  ! Arguments:
  !   n      intent(in)   columns in each block
  !   a, b   intent(in)   blocks, leading dimension ngpw_l
  !   s      intent(out)  overlap, (n, n)
  ! Parallelisation: MPI_GlobSumR2 of the overlap matrix.
  ! Spec section: Gamma inner product.
  !==========================================================================
  SUBROUTINE gamma_overlap(n, a, b, s)
    USE cell_types, ONLY: g0_stat, ngpw_l
    USE mympi, ONLY: MPI_GlobSumR2
    INTEGER, INTENT(IN) :: n
    COMPLEX(dp), INTENT(IN) :: a(ngpw_l, n), b(ngpw_l, n)
    REAL(dp), INTENT(OUT) :: s(n, n)

    s = 0.0_dp
    IF (n < 1) RETURN
    IF (ngpw_l > 0) THEN
      CALL DGEMM('T', 'N', n, n, 2 * ngpw_l, 2.0_dp, a, 2 * ngpw_l, b, 2 * ngpw_l, &
           0.0_dp, s, n)
      IF (g0_stat) CALL DGER(n, n, -1.0_dp, a, 2 * ngpw_l, b, 2 * ngpw_l, s, n)
    END IF
    CALL MPI_GlobSumR2(s, n * n)
  END SUBROUTINE gamma_overlap

  !==========================================================================
  ! align_gamma_block
  !--------------------------------------------------------------------------
  ! Purpose: rotate a Gamma occupied block onto the gauge of the previous set.
  ! Equation: S = <C_ref|C_new>. The orthogonal factor Q of S^T is the
  !   rotation that brings C_new onto C_ref. C_new <- C_new * Q.
  ! Arguments:
  !   n     intent(in)     columns
  !   ref   intent(in)     previous aligned block
  !   cur   intent(inout)  block to align
  ! Parallelisation: the overlap is summed. The SVD is local and identical.
  ! Spec section: subspace alignment before the Kolafa combination.
  !==========================================================================
  SUBROUTINE align_gamma_block(n, ref, cur)
    USE cell_types, ONLY: ngpw_l
    INTEGER, INTENT(IN) :: n
    COMPLEX(dp), INTENT(IN) :: ref(ngpw_l, n)
    COMPLEX(dp), INTENT(INOUT) :: cur(ngpw_l, n)
    REAL(dp), ALLOCATABLE :: s(:, :), m(:, :), u(:, :), vt(:, :), q(:, :), sigma(:), work(:)
    COMPLEX(dp), ALLOCATABLE :: out(:, :)
    INTEGER :: info, lwork, i, j, mcol
    REAL(dp) :: query(1)

    IF (n < 1) RETURN
    ALLOCATE(s(n, n), m(n, n), u(n, n), vt(n, n), q(n, n), sigma(n), out(ngpw_l, n))
    CALL gamma_overlap(n, ref, cur, s)
    m = TRANSPOSE(s)
    lwork = -1
    CALL DGESVD('A', 'A', n, n, m, n, sigma, u, n, vt, n, query, lwork, info)
    lwork = MAX(1, INT(query(1)))
    ALLOCATE(work(lwork))
    CALL DGESVD('A', 'A', n, n, m, n, sigma, u, n, vt, n, work, lwork, info)
    IF (info /= 0) THEN
      WRITE(6, '(A,I0)') 'KOLAFA: Gamma alignment SVD failed, info=', info
      STOP
    END IF
    q = 0.0_dp
    DO j = 1, n
      DO i = 1, n
        DO mcol = 1, n
          q(i, j) = q(i, j) + u(i, mcol) * vt(mcol, j)
        END DO
      END DO
    END DO
    out = (0.0_dp, 0.0_dp)
    DO j = 1, n
      DO i = 1, n
        out(1:ngpw_l, j) = out(1:ngpw_l, j) + cur(1:ngpw_l, i) * q(i, j)
      END DO
    END DO
    cur = out
    DEALLOCATE(s, m, u, vt, q, sigma, work, out)
  END SUBROUTINE align_gamma_block

  !==========================================================================
  ! align_k_block
  !--------------------------------------------------------------------------
  ! Purpose: rotate one k-point occupied block onto the previous gauge.
  ! Equation: S = C_ref^H C_new over rows 1..ngk_l. Q is the unitary polar
  !   factor of S^H. C_new <- C_new * Q. Padding rows stay zero.
  ! Arguments:
  !   npw, npwx  intent(in)     row count and leading dimension
  !   n          intent(in)     columns
  !   ref        intent(in)     previous aligned block
  !   cur        intent(inout)  block to align
  ! Parallelisation: k_overlap sums the overlap. The SVD is local.
  ! Spec section: 5.1, subspace alignment.
  !==========================================================================
  SUBROUTINE align_k_block(npw, npwx, n, ref, cur)
    USE linalg_k, ONLY: k_overlap
    INTEGER, INTENT(IN) :: npw, npwx, n
    COMPLEX(dp), INTENT(IN) :: ref(npwx, n)
    COMPLEX(dp), INTENT(INOUT) :: cur(npwx, n)
    COMPLEX(dp), ALLOCATABLE :: s(:, :), m(:, :), u(:, :), vh(:, :), q(:, :), work(:), out(:, :)
    REAL(dp), ALLOCATABLE :: sigma(:), rwork(:)
    COMPLEX(dp) :: query(1)
    INTEGER :: info, lwork

    IF (n < 1) RETURN
    ALLOCATE(s(n, n), m(n, n), u(n, n), vh(n, n), q(n, n), sigma(n), rwork(MAX(1, 5 * n)))
    ALLOCATE(out(npwx, n))
    CALL k_overlap(npw, npwx, n, ref, n, cur, s, n)
    m = CONJG(TRANSPOSE(s))
    lwork = -1
    CALL ZGESVD('A', 'A', n, n, m, n, sigma, u, n, vh, n, query, lwork, rwork, info)
    lwork = MAX(1, INT(REAL(query(1), dp)))
    ALLOCATE(work(lwork))
    CALL ZGESVD('A', 'A', n, n, m, n, sigma, u, n, vh, n, work, lwork, rwork, info)
    IF (info /= 0) THEN
      WRITE(6, '(A,I0)') 'KOLAFA: k-point alignment SVD failed, info=', info
      STOP
    END IF
    CALL ZGEMM('N', 'N', n, n, n, (1.0_dp, 0.0_dp), u, n, vh, n, (0.0_dp, 0.0_dp), q, n)
    out = (0.0_dp, 0.0_dp)
    IF (npw > 0) THEN
      CALL ZGEMM('N', 'N', npw, n, n, (1.0_dp, 0.0_dp), cur, npwx, q, n, &
           (0.0_dp, 0.0_dp), out, npwx)
    END IF
    cur = out
    DEALLOCATE(s, m, u, vh, q, work, out, sigma, rwork)
  END SUBROUTINE align_k_block

  !==========================================================================
  ! report_gamma_align
  !--------------------------------------------------------------------------
  ! Purpose: measure the overlap of the reference block with the aligned block.
  ! Equation: Hermiticity is max |S_ij - S_ji|. The smallest eigenvalue is
  !   that of the symmetric part of S.
  ! Arguments:
  !   n        intent(in)   columns
  !   ref      intent(in)   previous aligned block
  !   cur      intent(in)   aligned block
  !   herm     intent(out)  largest Hermiticity deviation
  !   mineig   intent(out)  smallest eigenvalue
  ! Parallelisation: the overlap is summed.
  ! Spec section: subspace alignment.
  !==========================================================================
  SUBROUTINE report_gamma_align(n, ref, cur, herm, mineig)
    USE cell_types, ONLY: ngpw_l
    INTEGER, INTENT(IN) :: n
    COMPLEX(dp), INTENT(IN) :: ref(ngpw_l, n), cur(ngpw_l, n)
    REAL(dp), INTENT(OUT) :: herm, mineig
    REAL(dp), ALLOCATABLE :: s(:, :), eval(:), work(:)
    INTEGER :: i, j, info, lwork
    REAL(dp) :: query(1)

    herm = 0.0_dp
    mineig = 1.0_dp
    IF (n < 1) RETURN
    ALLOCATE(s(n, n), eval(n))
    CALL gamma_overlap(n, ref, cur, s)
    DO j = 1, n
      DO i = 1, n
        herm = MAX(herm, ABS(s(i, j) - s(j, i)))
        s(i, j) = 0.5_dp * (s(i, j) + s(j, i))
      END DO
    END DO
    lwork = -1
    CALL DSYEV('N', 'U', n, s, n, eval, query, lwork, info)
    lwork = MAX(1, INT(query(1)))
    ALLOCATE(work(lwork))
    CALL DSYEV('N', 'U', n, s, n, eval, work, lwork, info)
    IF (info == 0) mineig = eval(1)
    DEALLOCATE(s, eval, work)
  END SUBROUTINE report_gamma_align

  !==========================================================================
  ! report_k_align
  !--------------------------------------------------------------------------
  ! Purpose: measure the overlap of the reference block with the aligned block.
  ! Equation: Hermiticity is max |S_ij - conj(S_ji)|. The smallest eigenvalue
  !   is that of the Hermitian part of S.
  ! Arguments: as report_gamma_align, with the k row counts.
  ! Parallelisation: k_overlap sums the overlap.
  ! Spec section: subspace alignment.
  !==========================================================================
  SUBROUTINE report_k_align(npw, npwx, n, ref, cur, herm, mineig)
    USE linalg_k, ONLY: k_overlap
    INTEGER, INTENT(IN) :: npw, npwx, n
    COMPLEX(dp), INTENT(IN) :: ref(npwx, n), cur(npwx, n)
    REAL(dp), INTENT(OUT) :: herm, mineig
    COMPLEX(dp), ALLOCATABLE :: s(:, :), work(:)
    REAL(dp), ALLOCATABLE :: eval(:), rwork(:)
    INTEGER :: i, j, info, lwork
    COMPLEX(dp) :: query(1)

    herm = 0.0_dp
    mineig = 1.0_dp
    IF (n < 1) RETURN
    ALLOCATE(s(n, n), eval(n), rwork(MAX(1, 3 * n - 2)))
    CALL k_overlap(npw, npwx, n, ref, n, cur, s, n)
    DO j = 1, n
      DO i = 1, n
        herm = MAX(herm, ABS(s(i, j) - CONJG(s(j, i))))
      END DO
    END DO
    DO j = 1, n
      DO i = 1, n
        s(i, j) = 0.5_dp * (s(i, j) + CONJG(s(j, i)))
      END DO
    END DO
    lwork = -1
    CALL ZHEEV('N', 'U', n, s, n, eval, query, lwork, rwork, info)
    lwork = MAX(1, INT(REAL(query(1), dp)))
    ALLOCATE(work(lwork))
    CALL ZHEEV('N', 'U', n, s, n, eval, work, lwork, rwork, info)
    IF (info == 0) mineig = eval(1)
    DEALLOCATE(s, eval, work, rwork)
  END SUBROUTINE report_k_align

  !==========================================================================
  ! gamma_ortho_block
  !--------------------------------------------------------------------------
  ! Purpose: orthonormalise one Gamma occupied block.
  ! Equation: S = C^T C with the Gamma metric, S = U^T U, C <- C * U^{-1}.
  !   Im c(G=0) is set to zero on the rank that owns G=0.
  ! Arguments:
  !   first  intent(in)     first column
  !   n      intent(in)     columns
  !   cp     intent(inout)  orbital array
  ! Parallelisation: the overlap is summed.
  ! Spec section: Gamma orthonormalisation.
  !==========================================================================
  SUBROUTINE gamma_ortho_block(first, n, cp)
    USE cell_types, ONLY: g0_stat, ngpw_l
    USE electronic_state, ONLY: nstate
    USE mympi, ONLY: MPI_GlobSumR2
    USE wfn_initialize, ONLY: UINV, clean_g0_imag
    INTEGER, INTENT(IN) :: first, n
    COMPLEX(dp), INTENT(INOUT) :: cp(ngpw_l, nstate)
    REAL(dp), ALLOCATABLE :: smat(:, :)

    IF (n < 1) RETURN
    ALLOCATE(smat(n, n))
    smat = 0.0_dp
    IF (ngpw_l > 0) CALL DSYRK('U', 'T', n, 2 * ngpw_l, 2.0_dp, cp(1, first), 2 * ngpw_l, &
         0.0_dp, smat, n)
    IF (g0_stat) CALL DGER(n, n, -1.0_dp, cp(1, first), 2 * ngpw_l, cp(1, first), 2 * ngpw_l, &
         smat, n)
    CALL MPI_GlobSumR2(smat, n * n)
    CALL UINV('U', smat, n, n)
    IF (ngpw_l > 0) CALL DTRMM('R', 'U', 'N', 'N', 2 * ngpw_l, n, 1.0_dp, smat, n, &
         cp(1, first), 2 * ngpw_l)
    IF (g0_stat) CALL clean_g0_imag(cp(1, first), n, ngpw_l)
    DEALLOCATE(smat)
  END SUBROUTINE gamma_ortho_block

  !==========================================================================
  ! wfn_extrapolate_store
  !--------------------------------------------------------------------------
  ! Purpose: align the converged occupied orbitals and push them into history.
  ! Equation: the new set is rotated onto the previous stored set, then
  !   history slot 1 becomes that aligned set and older slots shift back.
  ! Arguments:
  !   level  intent(in)  'ONE', 'LOW' or 'HIGH'
  ! Parallelisation: alignment overlaps are summed. Unowned k points are skipped.
  ! Spec section: Kolafa history of converged orbitals.
  !==========================================================================
  SUBROUTINE wfn_extrapolate_store(level)
    USE run_control, ONLY: kolafa_on
    USE cell_types, ONLY: gamma_point, ngpw_l
    USE electronic_state, ONLY: orb, nstate
    USE kpoint_types, ONLY: orb_k, ngk_l, ngkx_l, nkpt
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: ionode, n_cp_grps
    CHARACTER(LEN=*), INTENT(IN) :: level
    INTEGER :: ilev, slot, nblk, first(2), cnt(2), ib, ik, n
    INTEGER :: c0, c1
    REAL(dp) :: herm, mineig, herm_b, mineig_b
    COMPLEX(dp), ALLOCATABLE :: ref(:, :), cur(:, :)
    COMPLEX(dp), ALLOCATABLE :: refk(:, :), curk(:, :)

    IF (.NOT. kolafa_on .OR. .NOT. ready) RETURN
    ilev = level_index(level)
    CALL occ_blocks(nblk, first, cnt)
    herm = 0.0_dp
    mineig = 1.0_dp

    IF (gamma_point) THEN
      align_g = orb(1:ngpw_l, 1:nstate)
      IF (n_filled(ilev) > 0) THEN
        DO ib = 1, nblk
          n = cnt(ib)
          IF (n < 1) CYCLE
          c0 = first(ib)
          c1 = first(ib) + n - 1
          ALLOCATE(ref(ngpw_l, n), cur(ngpw_l, n))
          ref = hist_g(:, c0:c1, 1, ilev)
          cur = align_g(:, c0:c1)
          CALL align_gamma_block(n, ref, cur)
          align_g(:, c0:c1) = cur
          CALL report_gamma_align(n, ref, cur, herm_b, mineig_b)
          herm = MAX(herm, herm_b)
          mineig = MIN(mineig, mineig_b)
          DEALLOCATE(ref, cur)
        END DO
      END IF
      DO slot = n_hist, 2, -1
        hist_g(:, :, slot, ilev) = hist_g(:, :, slot - 1, ilev)
      END DO
      hist_g(:, :, 1, ilev) = align_g
    ELSE
      align_k = orb_k
      DO ik = 1, nkpt
        IF (n_cp_grps > 1) THEN
          IF (.NOT. k_pool_owns(ik)) CYCLE
        END IF
        IF (n_filled(ilev) > 0) THEN
          DO ib = 1, nblk
            n = cnt(ib)
            IF (n < 1) CYCLE
            c0 = first(ib)
            c1 = first(ib) + n - 1
            ALLOCATE(refk(ngkx_l, n), curk(ngkx_l, n))
            refk = hist_k(:, c0:c1, ik, 1, ilev)
            curk = align_k(:, c0:c1, ik)
            CALL align_k_block(ngk_l(ik), ngkx_l, n, refk, curk)
            align_k(:, c0:c1, ik) = curk
            CALL report_k_align(ngk_l(ik), ngkx_l, n, refk, curk, herm_b, mineig_b)
            herm = MAX(herm, herm_b)
            mineig = MIN(mineig, mineig_b)
            DEALLOCATE(refk, curk)
          END DO
        END IF
        IF (ngk_l(ik) < ngkx_l) align_k(ngk_l(ik) + 1:ngkx_l, :, ik) = (0.0_dp, 0.0_dp)
      END DO
      DO slot = n_hist, 2, -1
        hist_k(:, :, :, slot, ilev) = hist_k(:, :, :, slot - 1, ilev)
      END DO
      hist_k(:, :, :, 1, ilev) = align_k
    END IF

    IF (n_filled(ilev) < n_hist) n_filled(ilev) = n_filled(ilev) + 1
    IF (ionode) THEN
      WRITE(6, '(A,ES12.4,A,ES12.4)') 'KOLAFA_ALIGN herm=', herm, ' mineig=', mineig
      WRITE(6, '(A,A,A,I0)') 'KOLAFA store level=', TRIM(level), ' n=', n_filled(ilev)
    END IF
  END SUBROUTINE wfn_extrapolate_store

  !==========================================================================
  ! wfn_extrapolate_predict
  !--------------------------------------------------------------------------
  ! Purpose: write the Kolafa predictor into the occupied orbitals.
  ! Equation (6): psi_p = sum_{j=1}^{k+2} B_j * hist_j, with hist_1 the
  !   newest aligned set. The occupied blocks are then orthonormalised.
  !   Until the history is full, the current orbitals are left unchanged.
  ! Arguments:
  !   level  intent(in)  'ONE', 'LOW' or 'HIGH'
  ! Parallelisation: the combination is local. Orthonormalisation sums overlaps.
  ! Spec section: Kolafa equation (6) and Table 1.
  !==========================================================================
  SUBROUTINE wfn_extrapolate_predict(level)
    USE run_control, ONLY: kolafa_on
    USE cell_types, ONLY: g0_stat, gamma_point, ngpw_l
    USE electronic_state, ONLY: orb, nstate
    USE kpoint_types, ONLY: orb_k, ngk_l, ngkx_l, nkpt
    USE kpoints, ONLY: k_pool_owns
    USE linalg_k, ONLY: k_orthonormalize
    USE parallel_env, ONLY: ionode, n_cp_grps
    USE wfn_initialize, ONLY: clean_g0_imag
    CHARACTER(LEN=*), INTENT(IN) :: level
    INTEGER :: ilev, j, nblk, first(2), cnt(2), ib, ik, n, c0, c1, ig
    COMPLEX(dp), ALLOCATABLE :: block(:, :)

    IF (.NOT. kolafa_on .OR. .NOT. ready) RETURN
    ilev = level_index(level)
    IF (n_filled(ilev) < n_hist) THEN
      IF (ionode) WRITE(6, '(A,A,A,I0)') 'KOLAFA reuse level=', TRIM(level), ' n=', n_filled(ilev)
      RETURN
    END IF
    IF (ionode) WRITE(6, '(A,A,A,I0)') 'KOLAFA predict level=', TRIM(level), ' n=', n_filled(ilev)

    CALL occ_blocks(nblk, first, cnt)
    IF (gamma_point) THEN
      pred_g = hist_g(:, :, 1, ilev)
      pred_g = (0.0_dp, 0.0_dp)
      DO j = 1, n_hist
        pred_g = pred_g + coeff(j) * hist_g(:, :, j, ilev)
      END DO
      DO ib = 1, nblk
        n = cnt(ib)
        IF (n < 1) CYCLE
        c0 = first(ib)
        c1 = first(ib) + n - 1
        orb(1:ngpw_l, c0:c1) = pred_g(1:ngpw_l, c0:c1)
        IF (g0_stat .AND. ngpw_l > 0) THEN
          DO ig = c0, c1
            orb(1, ig) = CMPLX(REAL(orb(1, ig), dp), 0.0_dp, KIND=dp)
          END DO
        END IF
        CALL gamma_ortho_block(c0, n, orb)
      END DO
      IF (g0_stat) CALL clean_g0_imag(orb, nstate, ngpw_l)
    ELSE
      pred_k = (0.0_dp, 0.0_dp)
      DO j = 1, n_hist
        pred_k = pred_k + coeff(j) * hist_k(:, :, :, j, ilev)
      END DO
      DO ik = 1, nkpt
        IF (n_cp_grps > 1) THEN
          IF (.NOT. k_pool_owns(ik)) CYCLE
        END IF
        DO ib = 1, nblk
          n = cnt(ib)
          IF (n < 1) CYCLE
          c0 = first(ib)
          c1 = first(ib) + n - 1
          orb_k(:, c0:c1, ik) = pred_k(:, c0:c1, ik)
          ALLOCATE(block(ngkx_l, n))
          block = orb_k(:, c0:c1, ik)
          CALL k_orthonormalize(ngk_l(ik), ngkx_l, n, block)
          orb_k(:, c0:c1, ik) = block
          DEALLOCATE(block)
        END DO
        IF (ngk_l(ik) < ngkx_l) orb_k(ngk_l(ik) + 1:ngkx_l, :, ik) = (0.0_dp, 0.0_dp)
      END DO
    END IF
  END SUBROUTINE wfn_extrapolate_predict

END MODULE wfn_extrapolate
