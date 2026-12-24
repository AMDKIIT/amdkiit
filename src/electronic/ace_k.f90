! -----------------------------------------------------------------------------
! K7 ACE on the k path.
!
! Purpose
!   Low-rank exchange operator, one projector per k and per spin block.
!   The occupied SCF uses it in place of the pair loop after a rebuild.
!   Empty-band H_x stays the full occupied Fock operator (5.14).
!
! Public routines
!   ace_k_build          — xi from H_x|psi> of the occupied columns
!   ace_k_apply          — K_ACE on the occupied columns, and the 5.8 energy
!   ace_k_apply_vectors  — K_ACE on an arbitrary block at one k
!   ace_k_diagnostic     — rebuild comparison of K_ACE C with H_x C
!
! Spec sections: 5.8, 5.9, section 8 K7. Davidson k hybrids use the same xi.
! -----------------------------------------------------------------------------
MODULE ace_k
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: ace_k_build, ace_k_apply, ace_k_apply_vectors, ace_k_diagnostic, ace_k_valid

  ! Projector columns xi_k, same layout as orb_k. Occupied columns only.
  ! Padding rows and empty columns stay 0 and are not passed to BLAS.
  ! ace_k_nproj is the closed-shell width of that projector (columns 1:nproj).
  COMPLEX(dp), ALLOCATABLE :: xi(:, :, :)
  LOGICAL :: ace_k_valid = .FALSE.
  INTEGER :: ace_k_nproj = 0

CONTAINS

  ! Occupied column range of one spin. Same split as e_hfx_k.
  ! Closed shell is one block, 1 : nstate-k_nempty. An empty block has nblk < 1.
  SUBROUTINE ace_k_range(ispin, i1, nblk)
    USE electronic_state, ONLY: open_shell, n_el_down, n_el_up, nspin_den, nstate
    USE kpoint_types, ONLY: k_nempty
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ispin
    INTEGER, INTENT(OUT) :: i1, nblk

    IF (ispin == 2) THEN
      i1 = n_el_up + 1
      nblk = n_el_down
    ELSE IF (open_shell .AND. nspin_den == 2) THEN
      i1 = 1
      nblk = n_el_up
    ELSE
      i1 = 1
      nblk = nstate - k_nempty
    END IF
  END SUBROUTINE ace_k_range

  !==========================================================================
  ! ace_k_operator
  !--------------------------------------------------------------------------
  ! Purpose: K_ACE on one occupied block at one k.
  ! Equation (5.9): A = xi^H phi,  K_ACE phi = -xi * A.
  !   phi is the current occupied columns. No extra w_k and no -f.
  ! Arguments:
  !   ik                  intent(in)   k point
  !   i1, nblk            intent(in)   first column and number of columns
  !   kace(ngkx_l, nblk)  intent(out)  K_ACE phi, padding rows 0
  ! Parallelisation: xi^H phi is summed by k_overlap. The product is local.
  !   A failed call before the projector exists stops every rank.
  ! Spec section: 5.9.
  !==========================================================================
  !==========================================================================
  ! ace_k_gather
  !--------------------------------------------------------------------------
  ! Purpose: copy the orbitals of every k into a temporary when pools are on.
  ! Equation: c_full = sum over groups of the partial orb_k. A k this group
  !   does not own is zero in orb_k, so the sum is the orbital the owner holds.
  ! Arguments:
  !   c_full     intent(out)  allocated here when have_full is true
  !   have_full  intent(out)  true when MPI_GROUPS > 1
  ! Parallelisation: the sum is on cp_inter_grp. orb_k is not written.
  ! Spec section: 5.9, K8.
  !==========================================================================
  SUBROUTINE ace_k_gather(c_full, have_full)
    USE electronic_state, ONLY: nstate
    USE kpoint_types, ONLY: orb_k, ngkx_l, nkpt
    USE parallel_env, ONLY: cp_inter_grp, n_cp_grps
    USE mympi, ONLY: MPI_GlobSumC2
    IMPLICIT NONE
    COMPLEX(dp), ALLOCATABLE, INTENT(OUT) :: c_full(:, :, :)
    LOGICAL, INTENT(OUT) :: have_full

    have_full = n_cp_grps > 1
    IF (.NOT. have_full) RETURN
    ALLOCATE(c_full(ngkx_l, nstate, nkpt))
    c_full = orb_k
    CALL MPI_GlobSumC2(c_full, ngkx_l * nstate * nkpt, cp_inter_grp)
  END SUBROUTINE ace_k_gather

  SUBROUTINE ace_k_operator(ik, i1, nblk, kace, c_orb)
    USE kpoint_types, ONLY: orb_k, ngk_l, ngkx_l
    USE linalg_k, ONLY: k_overlap
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, i1, nblk
    COMPLEX(dp), INTENT(OUT) :: kace(ngkx_l, nblk)
    COMPLEX(dp), INTENT(IN), OPTIONAL :: c_orb(:, :, :)
    COMPLEX(dp), ALLOCATABLE :: amat(:, :), phi(:, :)
    INTEGER :: nloc

    kace = (0.0_dp, 0.0_dp)
    IF (.NOT. ace_k_valid .OR. .NOT. ALLOCATED(xi)) THEN
      WRITE(6, '(A)') 'ace_k_operator: the projector is not built'
      STOP
    END IF
    nloc = ngk_l(ik)
    ALLOCATE(amat(nblk, nblk), phi(ngkx_l, nblk))
    ! Contiguous copy: an assumed-shape section cannot be passed to k_overlap.
    IF (PRESENT(c_orb)) THEN
      phi = c_orb(:, i1:i1 + nblk - 1, ik)
    ELSE
      phi = orb_k(:, i1:i1 + nblk - 1, ik)
    END IF
    CALL k_overlap(nloc, ngkx_l, nblk, xi(1, i1, ik), nblk, phi, amat, nblk)
    IF (nloc > 0) THEN
      CALL ZGEMM('N', 'N', nloc, nblk, nblk, (-1.0_dp, 0.0_dp), xi(1, i1, ik), ngkx_l, &
           amat, nblk, (0.0_dp, 0.0_dp), kace, ngkx_l)
    END IF
    DEALLOCATE(amat, phi)
  END SUBROUTINE ace_k_operator

  ! 5.8 piece of one block at one k: w_k * sum_i (f_i/2) * Re(<c_i|op_i>).
  ! k_overlap has already summed the product, so the caller must not sum again.
  SUBROUTINE ace_k_trace(ik, i1, nblk, op, energy, c_orb)
    USE electronic_state, ONLY: occ
    USE kpoint_types, ONLY: orb_k, ngk_l, ngkx_l, wk
    USE linalg_k, ONLY: k_overlap
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, i1, nblk
    COMPLEX(dp), INTENT(IN) :: op(ngkx_l, nblk)
    REAL(dp), INTENT(INOUT) :: energy
    COMPLEX(dp), INTENT(IN), OPTIONAL :: c_orb(:, :, :)
    COMPLEX(dp), ALLOCATABLE :: prod(:, :), phi(:, :)
    INTEGER :: ii, nloc
    REAL(dp) :: fi

    nloc = ngk_l(ik)
    ALLOCATE(prod(nblk, nblk), phi(ngkx_l, nblk))
    IF (PRESENT(c_orb)) THEN
      phi = c_orb(:, i1:i1 + nblk - 1, ik)
    ELSE
      phi = orb_k(:, i1:i1 + nblk - 1, ik)
    END IF
    CALL k_overlap(nloc, ngkx_l, nblk, phi, nblk, op, prod, nblk)
    DO ii = 1, nblk
      fi = occ(i1 + ii - 1)
      energy = energy + wk(ik) * 0.5_dp * fi * REAL(prod(ii, ii), dp)
    END DO
    DEALLOCATE(prod, phi)
  END SUBROUTINE ace_k_trace

  !==========================================================================
  ! ace_k_build
  !--------------------------------------------------------------------------
  ! Purpose: build xi for every k and every occupied spin block.
  ! Equation (5.9): W = K C (the occupied columns of hx).
  !   M = C^H W, negative definite. -M = L L^H (ZPOTRF 'L').
  !   xi = W * inverse(L^H). M is not replaced by 0.5*(M+M^H).
  ! Arguments:
  !   hx(ngkx_l, nstate, nkpt)  intent(in)  H_x|psi> from e_hfx_k.
  !     Does not change hx or ehfx.
  !   n_occ                     intent(in), optional. Closed shell only.
  !     The projector is columns 1:n_occ. Absent uses ace_k_range
  !     (nstate - k_nempty). Davidson passes dav%nocc: its empty bands sit
  !     in nstate with occupation 0, and k_nempty stays 0.
  ! Parallelisation: M is summed by k_overlap. ZPOTRF and ZTRTRI run on
  !   every rank of that same matrix. info /= 0 stops every rank and
  !   reports ||M-M^H||. Rows passed to ZTRMM are ngk_l(ik).
  !   With k pools the local orb_k is zero on a k this group does not own.
  !   The build then uses a gathered copy and does not write it back.
  ! Spec section: 5.9, K8.
  !==========================================================================
  SUBROUTINE ace_k_build(hx, n_occ)
    USE electronic_state, ONLY: open_shell, nspin_den, nstate
    USE kpoint_types, ONLY: orb_k, ngk_l, ngkx_l, nkpt
    USE linalg_k, ONLY: k_overlap
    IMPLICIT NONE
    COMPLEX(dp), INTENT(IN) :: hx(:, :, :)
    INTEGER, INTENT(IN), OPTIONAL :: n_occ
    COMPLEX(dp), ALLOCATABLE :: amat(:, :), chol(:, :), cols(:, :), c_full(:, :, :)
    INTEGER :: i1, ii, ik, info, ispin, jj, nblk, nloc, nspin
    REAL(dp) :: herm
    LOGICAL :: have_full

  CALL tm_start(TM_ACE_K_BUILD)   ! timing
    ace_k_valid = .FALSE.
    ace_k_nproj = 0
    IF (PRESENT(n_occ)) THEN
      IF (open_shell .OR. nspin_den /= 1) THEN
        WRITE(6, '(A)') 'ace_k_build: n_occ is closed shell only'
        STOP
      END IF
      IF (n_occ < 1 .OR. n_occ > nstate) THEN
        WRITE(6, '(A,I0)') 'ace_k_build: n_occ is outside 1:nstate, n_occ=', n_occ
        STOP
      END IF
    END IF
    IF (ALLOCATED(xi)) THEN
      IF (SIZE(xi, 1) /= ngkx_l .OR. SIZE(xi, 2) /= nstate .OR. SIZE(xi, 3) /= nkpt) THEN
        DEALLOCATE(xi)
      END IF
    END IF
    IF (.NOT. ALLOCATED(xi)) ALLOCATE(xi(ngkx_l, nstate, nkpt))
    xi = (0.0_dp, 0.0_dp)
    CALL ace_k_gather(c_full, have_full)

    nspin = 1
    IF (open_shell .AND. nspin_den == 2) nspin = 2
    DO ispin = 1, nspin
      CALL ace_k_range(ispin, i1, nblk)
      IF (PRESENT(n_occ)) THEN
        i1 = 1
        nblk = n_occ
      END IF
      IF (nblk < 1) CYCLE
      IF (ispin == 1) ace_k_nproj = nblk
      DO ik = 1, nkpt
        nloc = ngk_l(ik)
        ALLOCATE(amat(nblk, nblk), chol(nblk, nblk), cols(ngkx_l, nblk))
        ! Contiguous copy: hx is assumed-shape, so an element cannot be
        ! passed to the assumed-size argument of k_overlap.
        cols = hx(:, i1:i1 + nblk - 1, ik)
        IF (have_full) THEN
          CALL k_overlap(nloc, ngkx_l, nblk, c_full(1, i1, ik), nblk, cols, amat, nblk)
        ELSE
          CALL k_overlap(nloc, ngkx_l, nblk, orb_k(1, i1, ik), nblk, cols, amat, nblk)
        END IF
        chol = -amat
        CALL ZPOTRF('L', nblk, chol, nblk, info)
        IF (info /= 0) THEN
          herm = 0.0_dp
          DO jj = 1, nblk
            DO ii = 1, nblk
              herm = herm + ABS(amat(ii, jj) - CONJG(amat(jj, ii)))**2
            END DO
          END DO
          herm = SQRT(herm)
          WRITE(6, '(A,I0,A,I0,A,I0,A,ES16.8)') 'ace_k_build: ZPOTRF info=', info, &
               ' spin=', ispin, ' ik=', ik, ' ||M-M^H||=', herm
          STOP
        END IF
        CALL ZTRTRI('L', 'N', nblk, chol, nblk, info)
        IF (info /= 0) THEN
          WRITE(6, '(A,I0,A,I0,A,I0)') 'ace_k_build: ZTRTRI info=', info, &
               ' spin=', ispin, ' ik=', ik
          STOP
        END IF
        xi(:, i1:i1 + nblk - 1, ik) = cols(:, :)
        IF (nloc > 0) THEN
          CALL ZTRMM('R', 'L', 'C', 'N', nloc, nblk, (1.0_dp, 0.0_dp), chol, nblk, &
               xi(1, i1, ik), ngkx_l)
        END IF
        DEALLOCATE(amat, chol, cols)
      END DO
    END DO
    IF (have_full) DEALLOCATE(c_full)
    ace_k_valid = .TRUE.
  CALL tm_stop(TM_ACE_K_BUILD)   ! timing
  END SUBROUTINE ace_k_build

  !==========================================================================
  ! ace_k_apply
  !--------------------------------------------------------------------------
  ! Purpose: replace H_x|psi> by K_ACE and set the exchange energy.
  ! Equation (5.9): K_ACE phi = -xi (xi^H phi) on the occupied columns.
  !   Equation (5.8): ehfx = sum_k w_k * sum_i (f_i/2) * Re(<c_i|K_ACE c_i>).
  !   w_q is already inside xi. Empty columns are 0.
  ! Arguments:
  !   hx(ngkx_l, nstate, nkpt)  intent(out)  K_ACE C, padding rows 0
  ! Parallelisation: the products are summed by k_overlap. That sum is the
  !   whole inner product, so ehfx is not summed again. Every rank holds
  !   the same ehfx. With k pools the trace uses a gathered copy of orb_k,
  !   so the sum over k is the full one on every rank.
  ! Spec section: 5.8, 5.9, K8.
  !==========================================================================
  SUBROUTINE ace_k_apply(hx)
    USE electronic_state, ONLY: ehfx, open_shell, nspin_den, nstate
    USE kpoint_types, ONLY: ngkx_l, nkpt
    IMPLICIT NONE
    COMPLEX(dp), INTENT(OUT) :: hx(:, :, :)
    COMPLEX(dp), ALLOCATABLE :: kace(:, :), c_full(:, :, :)
    INTEGER :: i1, ik, ispin, nblk, nspin
    LOGICAL :: have_full

  CALL tm_start(TM_ACE_K_APPLY)   ! timing
    hx = (0.0_dp, 0.0_dp)
    ehfx = 0.0_dp
    CALL ace_k_gather(c_full, have_full)
    nspin = 1
    IF (open_shell .AND. nspin_den == 2) nspin = 2
    DO ispin = 1, nspin
      CALL ace_k_range(ispin, i1, nblk)
      IF (nblk < 1) CYCLE
      ALLOCATE(kace(ngkx_l, nblk))
      DO ik = 1, nkpt
        IF (have_full) THEN
          CALL ace_k_operator(ik, i1, nblk, kace, c_full)
          hx(:, i1:i1 + nblk - 1, ik) = kace(:, :)
          CALL ace_k_trace(ik, i1, nblk, kace, ehfx, c_full)
        ELSE
          CALL ace_k_operator(ik, i1, nblk, kace)
          hx(:, i1:i1 + nblk - 1, ik) = kace(:, :)
          CALL ace_k_trace(ik, i1, nblk, kace, ehfx)
        END IF
      END DO
      DEALLOCATE(kace)
    END DO
    IF (have_full) DEALLOCATE(c_full)
  CALL tm_stop(TM_ACE_K_APPLY)   ! timing
  END SUBROUTINE ace_k_apply

  !==========================================================================
  ! ace_k_apply_vectors
  !--------------------------------------------------------------------------
  ! Purpose: K_ACE on an arbitrary block at one k. Davidson calls this on
  !   the subspace, which is not the occupied columns of orb_k.
  ! Equation (5.9): A = xi^H psi,  K_ACE psi = -xi * A.
  !   xi is columns 1:ace_k_nproj, the closed-shell projector from the last
  !   ace_k_build. w_q is already inside xi. No extra w_k and no -f.
  ! Arguments:
  !   ik                       intent(in)   k point
  !   nvec                     intent(in)   columns in psi
  !   psi(ngkx_l, nvec)        intent(in)   rows 1:ngk_l(ik) are read
  !   kace(ngkx_l, nvec)       intent(out)  K_ACE psi, padding rows 0
  ! Parallelisation: xi^H psi is summed by k_overlap. The product is local.
  !   A call before the projector exists, or on an open shell, stops every rank.
  ! Spec section: 5.9. Davidson k hybrids.
  !==========================================================================
  SUBROUTINE ace_k_apply_vectors(ik, nvec, psi, kace)
    USE electronic_state, ONLY: open_shell
    USE kpoint_types, ONLY: ngk_l, ngkx_l, nkpt
    USE linalg_k, ONLY: k_overlap
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, nvec
    COMPLEX(dp), INTENT(IN) :: psi(ngkx_l, nvec)
    COMPLEX(dp), INTENT(OUT) :: kace(ngkx_l, nvec)
    COMPLEX(dp), ALLOCATABLE :: amat(:, :)
    INTEGER :: nloc, nproj

    kace = (0.0_dp, 0.0_dp)
    IF (open_shell) THEN
      WRITE(6, '(A)') 'ace_k_apply_vectors: closed shell only'
      STOP
    END IF
    IF (.NOT. ace_k_valid .OR. .NOT. ALLOCATED(xi) .OR. ace_k_nproj < 1) THEN
      WRITE(6, '(A)') 'ace_k_apply_vectors: the projector is not built'
      STOP
    END IF
    IF (ik < 1 .OR. ik > nkpt .OR. nvec < 1) THEN
      WRITE(6, '(A)') 'ace_k_apply_vectors: ik or nvec is out of range'
      STOP
    END IF
    nloc = ngk_l(ik)
    nproj = ace_k_nproj
    ALLOCATE(amat(nproj, nvec))
    CALL k_overlap(nloc, ngkx_l, nproj, xi(1, 1, ik), nvec, psi, amat, nproj)
    IF (nloc > 0) THEN
      CALL ZGEMM('N', 'N', nloc, nvec, nproj, (-1.0_dp, 0.0_dp), xi(1, 1, ik), ngkx_l, &
           amat, nproj, (0.0_dp, 0.0_dp), kace, ngkx_l)
    END IF
    DEALLOCATE(amat)
  END SUBROUTINE ace_k_apply_vectors

  !==========================================================================
  ! ace_k_diagnostic
  !--------------------------------------------------------------------------
  ! Purpose: at a rebuild, compare K_ACE C with the full H_x C.
  ! Equation (5.9): on the occupied subspace K_ACE C = W = hx.
  !   Equation (5.8): E = sum_k w_k * sum_i (f_i/2) * Re(<c_i|op_i>),
  !   once for hx and once for K_ACE C. The pair-sum ehfx is left unchanged.
  !   |sum_s E(hx) - ehfx| is the check that hx is the K of 5.8.
  ! Arguments:
  !   hx(ngkx_l, nstate, nkpt)  intent(in)  full H_x|psi>
  ! Parallelisation: column norms are local sums, then one MPI sum.
  !   The traces come from k_overlap. Only the I/O rank prints.
  ! Spec section: 5.8, 5.9, section 8 K7.
  !==========================================================================
  SUBROUTINE ace_k_diagnostic(hx)
    USE electronic_state, ONLY: ehfx, open_shell, nspin_den
    USE kpoint_types, ONLY: ngk_l, ngkx_l, nkpt
    USE parallel_env, ONLY: ionode
    USE mympi, ONLY: MPI_GlobSumR2s
    IMPLICIT NONE
    COMPLEX(dp), INTENT(IN) :: hx(:, :, :)
    COMPLEX(dp), ALLOCATABLE :: kace(:, :), c_full(:, :, :)
    INTEGER :: i1, ii, ik, ispin, m, nblk, nloc, nspin
    REAL(dp) :: diff_sq, e_ace, e_full, e_trace, hx_sq, rel
    LOGICAL :: have_full

    nspin = 1
    IF (open_shell .AND. nspin_den == 2) nspin = 2
    e_trace = 0.0_dp
    CALL ace_k_gather(c_full, have_full)
    IF (ionode) WRITE(6, '(A)') 'K7_ACE rebuild'
    DO ispin = 1, nspin
      CALL ace_k_range(ispin, i1, nblk)
      IF (nblk < 1) CYCLE
      e_full = 0.0_dp
      e_ace = 0.0_dp
      ALLOCATE(kace(ngkx_l, nblk))
      DO ik = 1, nkpt
        nloc = ngk_l(ik)
        IF (have_full) THEN
          CALL ace_k_operator(ik, i1, nblk, kace, c_full)
        ELSE
          CALL ace_k_operator(ik, i1, nblk, kace)
        END IF
        diff_sq = 0.0_dp
        hx_sq = 0.0_dp
        DO ii = 1, nblk
          DO m = 1, nloc
            diff_sq = diff_sq + ABS(kace(m, ii) - hx(m, i1 + ii - 1, ik))**2
            hx_sq = hx_sq + ABS(hx(m, i1 + ii - 1, ik))**2
          END DO
        END DO
        CALL MPI_GlobSumR2s(diff_sq)
        CALL MPI_GlobSumR2s(hx_sq)
        IF (hx_sq > 0.0_dp) THEN
          rel = SQRT(diff_sq / hx_sq)
        ELSE
          rel = 0.0_dp
        END IF
        IF (have_full) THEN
          CALL ace_k_trace(ik, i1, nblk, hx(:, i1:i1 + nblk - 1, ik), e_full, c_full)
          CALL ace_k_trace(ik, i1, nblk, kace, e_ace, c_full)
        ELSE
          CALL ace_k_trace(ik, i1, nblk, hx(:, i1:i1 + nblk - 1, ik), e_full)
          CALL ace_k_trace(ik, i1, nblk, kace, e_ace)
        END IF
        IF (ionode) WRITE(6, '(A,I0,A,I0,A,ES24.16)') 'K7_ACE spin=', ispin, &
             ' ik=', ik, ' rel=', rel
      END DO
      DEALLOCATE(kace)
      e_trace = e_trace + e_full
      IF (ionode) WRITE(6, '(A,I0,A,ES24.16,A,ES24.16,A,ES24.16)') 'K7_ACE spin=', &
           ispin, ' E_full=', e_full, ' E_ace=', e_ace, ' diff=', ABS(e_ace - e_full)
    END DO
    IF (have_full) DEALLOCATE(c_full)
    IF (ionode) THEN
      WRITE(6, '(A,ES24.16)') 'K7_ACE trace_vs_ehfx=', ABS(e_trace - ehfx)
      FLUSH(6)
    END IF
  END SUBROUTINE ace_k_diagnostic

END MODULE ace_k
