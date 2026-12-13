! -----------------------------------------------------------------------------
! K3-0 acceptance checks for the initial guess at k. Called from initialize
! after the orbital guess. Returns at once unless AMDKIIT_K3_CHECKS is set.
! On the Gamma path only the ewald tag runs (K4G). The other tags need the
! k-point guess.
!
! Purpose
!   Print the lines read by regtest/k3_guess_check.py and
!   regtest/k3_ewald_check.py. AMDKIIT_K3_CHECKS is a comma-separated list of
!   basic  — fill counts, C^H C - I, Hred energies, block energies, padding
!   phase  — rebuild the guess with exp(-i k.R) and compare (K3-0b)
!   gamma  — k = 0 against wfn_initialize_orb in the same process (K3-0a)
!   ewald  — E_sr and its forces with nlp and nlp+1 image shells (5.12)
!
! Public routines
!   k3_run_checks
!
! Spec sections: 8 (K3-0a through K3-0f, K3 Ewald test), 5.11, 5.12.
! -----------------------------------------------------------------------------
MODULE k3_checks
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: k3_run_checks

CONTAINS

  !==========================================================================
  ! k3_run_checks
  !--------------------------------------------------------------------------
  ! Purpose: run the checks named in AMDKIIT_K3_CHECKS.
  ! Equation: none.
  ! Arguments: none.
  ! Parallelisation: that of the checks.
  ! Spec section: 8 (K3-0).
  !==========================================================================
  SUBROUTINE k3_run_checks()
    USE cell_types, ONLY: gamma_point
    IMPLICIT NONE
    CHARACTER(LEN=64) :: which
    INTEGER :: length, status

    CALL GET_ENVIRONMENT_VARIABLE('AMDKIIT_K3_CHECKS', which, length, status)
    IF (status /= 0 .OR. length < 1) RETURN
    ! K4G: Gamma must not enter basic, phase or gamma. Those need orb_k.
    IF (gamma_point) THEN
      IF (INDEX(which, 'ewald') > 0) CALL k3_ewald()
      RETURN
    END IF
    IF (INDEX(which, 'ewald') > 0) CALL k3_ewald()
    IF (INDEX(which, 'basic') > 0) CALL k3_basic()
    IF (INDEX(which, 'phase') > 0) CALL k3_phase()
    ! Last: the Gamma guess frees the atomic tables cat, oc and NUMAOR.
    IF (INDEX(which, 'gamma') > 0) CALL k3_gamma()
  END SUBROUTINE k3_run_checks

  !==========================================================================
  ! k3_basic
  !--------------------------------------------------------------------------
  ! Purpose: K3-0c, K3-0e, K3-0f and the energies compared by K3-0d.
  ! Equation: per k and spin block, S = C^H C (5.1), max |S - I|, smallest
  !   column norm; eigenvalues of C^H H C; eigenvalues e of Hred (5.11 c);
  !   largest |orb_k| over the padding rows m > ngk_l(ik) (D2).
  ! Arguments: none.
  ! Parallelisation: sums inside k_overlap and apply_H_k. The padding
  !   maximum is reduced with MPI_GlobMaxR2s. The ionode prints.
  ! Spec section: 8 (K3-0c, d, e, f).
  !==========================================================================
  SUBROUTINE k3_basic()
    USE kpoint_types, ONLY: orb_k, ngk_l, ngkx_l, nkpt
    USE electronic_state, ONLY: nstate, occ
    USE linalg_k, ONLY: k_overlap
    USE mympi, ONLY: MPI_GlobMaxR2s
    USE parallel_env, ONLY: ionode
    USE wfn_initialize_k, ONLY: k_guess_blocks, kguess_eig, kguess_n_atomic, &
         kguess_n_ind, kguess_n_random, kguess_n_random_occ
    IMPLICIT NONE
    INTEGER :: ik, ib, nblk, first(2), cnt(2), n, f, i, j, n_occ
    REAL(dp) :: max_abs, min_norm, pad
    REAL(dp), ALLOCATABLE :: eig(:)
    COMPLEX(dp), ALLOCATABLE :: s(:, :)
    COMPLEX(dp) :: diff

    CALL k_guess_blocks(nblk, first, cnt)
    DO ik = 1, nkpt
      DO ib = 1, nblk
        n = cnt(ib)
        f = first(ib)
        n_occ = 0
        DO j = f, f + n - 1
          IF (occ(j) > 0.0_dp) n_occ = n_occ + 1
        END DO
        IF (ionode) THEN
          WRITE(6, '(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') 'K3_FILL ik=', ik, ' spin=', ib, &
               ' n_s=', n, ' n_occ=', n_occ, ' n_atomic=', kguess_n_atomic(ib, ik), &
               ' n_random=', kguess_n_random(ib, ik), &
               ' n_random_occ=', kguess_n_random_occ(ib, ik)
        END IF
        IF (n < 1) CYCLE

        ALLOCATE(s(n, n), eig(n))
        CALL k_overlap(ngk_l(ik), ngkx_l, n, orb_k(:, f:f + n - 1, ik), &
             n, orb_k(:, f:f + n - 1, ik), s, n)
        max_abs = 0.0_dp
        min_norm = HUGE(1.0_dp)
        DO j = 1, n
          DO i = 1, n
            diff = s(i, j)
            IF (i == j) diff = diff - (1.0_dp, 0.0_dp)
            max_abs = MAX(max_abs, ABS(diff))
          END DO
          min_norm = MIN(min_norm, SQRT(MAX(REAL(s(j, j), dp), 0.0_dp)))
        END DO
        IF (ionode) THEN
          WRITE(6, '(A,I0,A,I0,A,I0,A)') 'K3_ORTHO ik=', ik, ' spin=', ib, ' n=', n, &
               ' max_abs=' // TRIM(k3_token(max_abs)) // ' min_norm=' // TRIM(k3_token(min_norm))
        END IF

        CALL k3_block_energies(ik, f, n, eig)
        IF (ionode) THEN
          WRITE(6, '(A,I0,A,I0,A,I0)') 'K3_EIG ik=', ik, ' spin=', ib, ' n=', n
          CALL k3_write_vals('K3_EIG_VAL', eig, n)
        END IF
        DEALLOCATE(s, eig)
      END DO
      IF (ionode) THEN
        WRITE(6, '(A,I0,A,I0)') 'K3_AO ik=', ik, ' n=', kguess_n_ind(ik)
        CALL k3_write_vals('K3_AO_VAL', kguess_eig(:, ik), kguess_n_ind(ik))
        FLUSH(6)
      END IF
    END DO

    pad = 0.0_dp
    DO ik = 1, nkpt
      DO j = 1, nstate
        DO i = ngk_l(ik) + 1, ngkx_l
          pad = MAX(pad, ABS(orb_k(i, j, ik)))
        END DO
      END DO
    END DO
    CALL MPI_GlobMaxR2s(pad)
    IF (ionode) THEN
      WRITE(6, '(A)') 'K3_PAD max_abs=' // TRIM(k3_token(pad))
      FLUSH(6)
    END IF
  END SUBROUTINE k3_basic

  !==========================================================================
  ! k3_phase
  !--------------------------------------------------------------------------
  ! Purpose: K3-0b. Build the guess a second time with the factor
  !   exp(-i k.R) on every atom and compare with the guess without it.
  ! Equation (5.11 b): the factor is a diagonal unitary change of the atomic
  !   basis, so Hred energies, block energies and the block subspaces must
  !   not change. Printed: e of Hred, eigenvalues of C^H H C, and the
  !   singular values of C_ref^H C_phase per k and spin block.
  ! Arguments: none.
  ! Parallelisation: that of k_guess_build, k_overlap and apply_H_k.
  ! Spec section: 8 (K3-0b), 5.11 b.
  !==========================================================================
  SUBROUTINE k3_phase()
    USE kpoint_types, ONLY: orb_k, ngk_l, ngkx_l, nkpt
    USE linalg_k, ONLY: k_overlap
    USE parallel_env, ONLY: ionode
    USE wfn_initialize_k, ONLY: k_guess_blocks, k_guess_build, kguess_eig, &
         kguess_n_ind, kguess_with_phase
    IMPLICIT NONE
    INTEGER :: ik, ib, nblk, first(2), cnt(2), n, f
    REAL(dp), ALLOCATABLE :: eig(:), sv(:)
    COMPLEX(dp), ALLOCATABLE :: c_ref(:, :, :), ovl(:, :)

    ALLOCATE(c_ref(SIZE(orb_k, 1), SIZE(orb_k, 2), SIZE(orb_k, 3)))
    c_ref = orb_k
    kguess_with_phase = .TRUE.
    CALL k_guess_build(.FALSE.)

    CALL k_guess_blocks(nblk, first, cnt)
    DO ik = 1, nkpt
      IF (ionode) THEN
        WRITE(6, '(A,I0,A,I0)') 'K3_PHASE_AO ik=', ik, ' n=', kguess_n_ind(ik)
        CALL k3_write_vals('K3_PHASE_AO_VAL', kguess_eig(:, ik), kguess_n_ind(ik))
      END IF
      DO ib = 1, nblk
        n = cnt(ib)
        f = first(ib)
        IF (n < 1) CYCLE
        ALLOCATE(ovl(n, n), sv(n), eig(n))
        CALL k_overlap(ngk_l(ik), ngkx_l, n, c_ref(:, f:f + n - 1, ik), &
             n, orb_k(:, f:f + n - 1, ik), ovl, n)
        CALL k3_singular_values(n, ovl, sv)
        CALL k3_block_energies(ik, f, n, eig)
        IF (ionode) THEN
          WRITE(6, '(A,I0,A,I0,A,I0)') 'K3_PHASE_SV ik=', ik, ' spin=', ib, ' n=', n
          CALL k3_write_vals('K3_PHASE_SV_VAL', sv, n)
          WRITE(6, '(A,I0,A,I0,A,I0)') 'K3_PHASE_EIG ik=', ik, ' spin=', ib, ' n=', n
          CALL k3_write_vals('K3_PHASE_EIG_VAL', eig, n)
          FLUSH(6)
        END IF
        DEALLOCATE(ovl, sv, eig)
      END DO
    END DO

    ! Back to the production guess, so the run continues as without the check.
    kguess_with_phase = .FALSE.
    CALL k_guess_build(.FALSE.)
    DEALLOCATE(c_ref)
  END SUBROUTINE k3_phase

  !==========================================================================
  ! k3_gamma
  !--------------------------------------------------------------------------
  ! Purpose: K3-0a. One k point at k = 0 against the Gamma guess.
  ! Equation: wfn_initialize_orb fills orb on the half sphere. Expanded onto
  !   both halves, c(-G) = conj(c(G)), it is compared with orb_k per spin
  !   block through the singular values of C_Gamma^H C_k. The Gamma band
  !   energies are the eigenvalues of orb^T H orb from apply_H and gamma_overlap
  !   (factor 2 and G=0 correction inside gamma_overlap, Gamma metric).
  ! Arguments: none.
  ! Parallelisation: gamma_overlap is summed here with MPI_GlobSumR2. The small
  !   eigenproblem runs on the I/O rank of the group and is broadcast.
  !   wfn_initialize_orb allocates orb and dorb, and apply_H allocates the
  !   Gamma projection array beta_psi. All three are freed again here, because the
  !   k path does not own them.
  ! Spec section: 8 (K3-0a), 5.11 a.
  !==========================================================================
  SUBROUTINE k3_gamma()
    USE cell_types, ONLY: ngpw_l
    USE kpoint_types, ONLY: orb_k, igk, ngk_l, ngkx_l, nkpt, xk
    USE electronic_state, ONLY: orb, dorb
    USE ions_types, ONLY: beta_psi
    USE apply_h_mod, ONLY: apply_H
    USE linalg_k, ONLY: k_overlap
    USE mympi, ONLY: MPI_GlobSumR2, MPI_IBcast, MPI_RBcast
    USE parallel_env, ONLY: cp_ionode, ionode
    USE wfn_initialize, ONLY: gamma_overlap, wfn_initialize_orb
    USE wfn_initialize_k, ONLY: k_guess_blocks
    IMPLICIT NONE
    INTEGER :: ib, nblk, first(2), cnt(2), n, f, j, m, slot, info, lwork, ibuf(1)
    REAL(dp), ALLOCATABLE :: sv(:), eig(:), a(:, :), work(:)
    COMPLEX(dp), ALLOCATABLE :: cexp(:, :), ovl(:, :), cg(:, :), hc(:, :)

    IF (nkpt /= 1) THEN
      IF (ionode) WRITE(6, '(A)') 'K3_GAMMA: this check needs exactly one k point'
      STOP
    END IF
    IF (DOT_PRODUCT(xk(:, 1), xk(:, 1)) > 1.0e-16_dp) THEN
      IF (ionode) WRITE(6, '(A)') 'K3_GAMMA: this check requires k = 0'
      STOP
    END IF

    CALL wfn_initialize_orb
    CALL k_guess_blocks(nblk, first, cnt)
    DO ib = 1, nblk
      n = cnt(ib)
      f = first(ib)
      IF (n < 1) CYCLE
      ALLOCATE(cexp(ngkx_l, n), ovl(n, n), sv(n), eig(n))
      cexp = (0.0_dp, 0.0_dp)
      DO j = 1, n
        DO m = 1, ngk_l(1)
          slot = igk(m, 1)
          IF (slot <= ngpw_l) THEN
            cexp(m, j) = orb(slot, f + j - 1)
          ELSE
            cexp(m, j) = CONJG(orb(slot - ngpw_l, f + j - 1))
          END IF
        END DO
      END DO
      CALL k_overlap(ngk_l(1), ngkx_l, n, cexp, n, orb_k(:, f:f + n - 1, 1), ovl, n)
      CALL k3_singular_values(n, ovl, sv)

      ALLOCATE(cg(ngpw_l, n), hc(ngpw_l, n), a(n, n))
      cg(:, 1:n) = orb(:, f:f + n - 1)
      CALL apply_H(n, cg, hc)
      CALL gamma_overlap(ngpw_l, n, n, a, cg, hc)
      CALL MPI_GlobSumR2(a, n*n)
      a = 0.5_dp * (a + TRANSPOSE(a))
      info = 0
      eig = 0.0_dp
      IF (cp_ionode) THEN
        lwork = MAX(1, 3*n - 1)
        ALLOCATE(work(lwork))
        CALL DSYEV('N', 'U', n, a, n, eig, work, lwork, info)
        DEALLOCATE(work)
      END IF
      ibuf(1) = info
      CALL MPI_IBcast(ibuf, 1)
      IF (ibuf(1) /= 0) THEN
        IF (ionode) WRITE(6, '(A,I0)') 'K3_GAMMA: DSYEV info=', ibuf(1)
        STOP
      END IF
      CALL MPI_RBcast(eig, n)

      IF (ionode) THEN
        WRITE(6, '(A,I0,A,I0)') 'K3_GAMMA_SV spin=', ib, ' n=', n
        CALL k3_write_vals('K3_GAMMA_SV_VAL', sv, n)
        WRITE(6, '(A,I0,A,I0)') 'K3_GAMMA_EIG spin=', ib, ' n=', n
        CALL k3_write_vals('K3_GAMMA_EIG_VAL', eig, n)
        FLUSH(6)
      END IF
      DEALLOCATE(cexp, ovl, sv, eig, cg, hc, a)
    END DO
    DEALLOCATE(orb, dorb)
    IF (ASSOCIATED(beta_psi)) DEALLOCATE(beta_psi)
  END SUBROUTINE k3_gamma

  !==========================================================================
  ! k3_block_energies
  !--------------------------------------------------------------------------
  ! Purpose: eigenvalues of C^H H C for columns first..first+n-1 of orb_k.
  ! Equation (5.7): lambda = C^H (H C) with H C from apply_H_k at the initial
  !   potential V_POT(:,1); lambda <- 0.5*(lambda + lambda^H); ZHEEV.
  ! Arguments:
  !   ik, first, n  intent(in)   k point, first column, block size
  !   eig(n)        intent(out)  ascending
  ! Parallelisation: sums inside apply_H_k and k_lagrange. ZHEEV runs on the
  !   I/O rank of the group; eig is broadcast.
  ! Spec section: 8 (K3-0a, b, d), 5.7.
  !==========================================================================
  SUBROUTINE k3_block_energies(ik, first, n, eig)
    USE kpoint_types, ONLY: orb_k, ngk_l, ngkx_l
    USE apply_h_k_mod, ONLY: apply_H_k
    USE linalg_k, ONLY: k_lagrange
    USE mympi, ONLY: MPI_IBcast, MPI_RBcast
    USE parallel_env, ONLY: cp_ionode, ionode
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, first, n
    REAL(dp), INTENT(OUT) :: eig(n)
    INTEGER :: info, lwork, ibuf(1)
    REAL(dp), ALLOCATABLE :: rwork(:)
    COMPLEX(dp), ALLOCATABLE :: c(:, :), hc(:, :), lam(:, :), work(:)

    ALLOCATE(c(ngkx_l, n), hc(ngkx_l, n), lam(n, n))
    c(:, 1:n) = orb_k(:, first:first + n - 1, ik)
    CALL apply_H_k(ik, 1, n, c, hc)
    CALL k_lagrange(ngk_l(ik), ngkx_l, n, c, hc, lam)
    lam = 0.5_dp * (lam + CONJG(TRANSPOSE(lam)))
    info = 0
    eig = 0.0_dp
    IF (cp_ionode) THEN
      lwork = MAX(1, 4*n)
      ALLOCATE(work(lwork), rwork(MAX(1, 3*n - 2)))
      CALL ZHEEV('N', 'U', n, lam, n, eig, work, lwork, rwork, info)
      DEALLOCATE(work, rwork)
    END IF
    ibuf(1) = info
    CALL MPI_IBcast(ibuf, 1)
    IF (ibuf(1) /= 0) THEN
      IF (ionode) WRITE(6, '(A,I0)') 'K3 checks: ZHEEV info=', ibuf(1)
      STOP
    END IF
    CALL MPI_RBcast(eig, n)
    DEALLOCATE(c, hc, lam)
  END SUBROUTINE k3_block_energies

  !==========================================================================
  ! k3_singular_values
  !--------------------------------------------------------------------------
  ! Purpose: singular values of a small square complex matrix.
  ! Equation: A = U diag(sv) V^H, ZGESVD with no vectors. Two orthonormal
  !   blocks span the same subspace when every singular value of A^H B is 1.
  ! Arguments:
  !   n         intent(in)
  !   a(n, n)   intent(inout)  destroyed
  !   sv(n)     intent(out)    descending
  ! Parallelisation: ZGESVD runs on the I/O rank of the group; sv is broadcast.
  ! Spec section: 8 (K3-0a, K3-0b).
  !==========================================================================
  SUBROUTINE k3_singular_values(n, a, sv)
    USE mympi, ONLY: MPI_IBcast, MPI_RBcast
    USE parallel_env, ONLY: cp_ionode, ionode
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    COMPLEX(dp), INTENT(INOUT) :: a(n, n)
    REAL(dp), INTENT(OUT) :: sv(n)
    INTEGER :: info, lwork, ibuf(1)
    REAL(dp), ALLOCATABLE :: rwork(:)
    COMPLEX(dp), ALLOCATABLE :: work(:)
    COMPLEX(dp) :: udum(1, 1), vdum(1, 1)

    info = 0
    sv = 0.0_dp
    IF (cp_ionode) THEN
      lwork = MAX(1, 6*n)
      ALLOCATE(work(lwork), rwork(MAX(1, 5*n)))
      CALL ZGESVD('N', 'N', n, n, a, n, sv, udum, 1, vdum, 1, work, lwork, rwork, info)
      DEALLOCATE(work, rwork)
    END IF
    ibuf(1) = info
    CALL MPI_IBcast(ibuf, 1)
    IF (ibuf(1) /= 0) THEN
      IF (ionode) WRITE(6, '(A,I0)') 'K3 checks: ZGESVD info=', ibuf(1)
      STOP
    END IF
    CALL MPI_RBcast(sv, n)
  END SUBROUTINE k3_singular_values

  !==========================================================================
  ! k3_ewald
  !--------------------------------------------------------------------------
  ! Purpose: the 5.12 Ewald test. Print the cell, the atoms, and E_sr and its
  !   forces from the unchanged routine e_sr with nlp and with nlp+1 shells.
  ! Equation (5.12): nlp = ceiling((R_c + r_max)/h_min), set by
  !   k_ewald_shells. e_sr is called with TFOR = .TRUE. so that it also
  !   returns the forces. The CPU time of that first call is printed as
  !   K4G_ESR_TIME. nlp and TFOR are restored afterwards.
  ! Arguments: none.
  ! Parallelisation: e_sr sums E_sr over ranks. Each rank holds the forces of
  !   its own atoms, so the copies are summed with MPI_GlobSumR2. The ionode
  !   prints.
  ! Spec section: 5.12, 8 (K3 Ewald test).
  !==========================================================================
  SUBROUTINE k3_ewald()
    USE cell_types, ONLY: a_cell, nlp
    USE electronic_state, ONLY: esr
    USE ions_types, ONLY: atco, atom_p_sp, force, NA_MAX, sp_t, zv
    USE run_control, ONLY: TFOR
    USE total_energy, ONLY: e_sr
    USE total_energy_k, ONLY: ewald_h_min, ewald_r_c, ewald_r_max
    USE mympi, ONLY: MPI_GlobSumR2
    USE parallel_env, ONLY: ionode
    IMPLICIT NONE
    LOGICAL :: tfor_save
    INTEGER :: nlp_save, i, is, ia
    REAL(dp) :: esr0, esr1, t0, t1
    REAL(dp), ALLOCATABLE :: f0(:, :, :), f1(:, :, :)

    tfor_save = TFOR
    nlp_save = nlp
    ALLOCATE(f0(3, NA_MAX, sp_t), f1(3, NA_MAX, sp_t))

    TFOR = .TRUE.
    CALL CPU_TIME(t0)
    CALL e_sr
    CALL CPU_TIME(t1)
    esr0 = esr
    f0 = force
    CALL MPI_GlobSumR2(f0, 3*NA_MAX*sp_t)

    nlp = nlp_save + 1
    CALL e_sr
    esr1 = esr
    f1 = force
    CALL MPI_GlobSumR2(f1, 3*NA_MAX*sp_t)

    nlp = nlp_save
    TFOR = tfor_save
    esr = esr0

    IF (ionode) THEN
      WRITE(6, '(A,I0,A)') 'K3_EWALD nlp=', nlp, ' h_min=' // TRIM(k3_token(ewald_h_min)) // &
           ' r_c=' // TRIM(k3_token(ewald_r_c)) // ' r_max=' // TRIM(k3_token(ewald_r_max))
      DO i = 1, 3
        WRITE(6, '(A,I0,A)') 'K3_EWALD_A i=', i, ' x=' // TRIM(k3_token(a_cell(1, i))) // &
             ' y=' // TRIM(k3_token(a_cell(2, i))) // ' z=' // TRIM(k3_token(a_cell(3, i)))
      END DO
      DO is = 1, sp_t
        DO ia = 1, atom_p_sp(is)
          WRITE(6, '(A,I0,A,I0,A)') 'K3_EWALD_ATOM is=', is, ' ia=', ia, &
               ' zv=' // TRIM(k3_token(REAL(zv(is), dp))) // &
               ' x=' // TRIM(k3_token(atco(1, ia, is))) // &
               ' y=' // TRIM(k3_token(atco(2, ia, is))) // &
               ' z=' // TRIM(k3_token(atco(3, ia, is)))
        END DO
      END DO
      WRITE(6, '(A)') 'K3_EWALD_ESR nlp=' // TRIM(k3_token(esr0)) // ' nlp1=' // TRIM(k3_token(esr1))
      WRITE(6, '(A)') 'K4G_ESR_TIME seconds=' // TRIM(k3_token(t1 - t0))
      DO is = 1, sp_t
        DO ia = 1, atom_p_sp(is)
          WRITE(6, '(A,I0,A,I0,A)') 'K3_EWALD_F is=', is, ' ia=', ia, &
               ' fx=' // TRIM(k3_token(f0(1, ia, is))) // &
               ' fy=' // TRIM(k3_token(f0(2, ia, is))) // &
               ' fz=' // TRIM(k3_token(f0(3, ia, is)))
        END DO
      END DO
      DO is = 1, sp_t
        DO ia = 1, atom_p_sp(is)
          WRITE(6, '(A,I0,A,I0,A)') 'K3_EWALD_F1 is=', is, ' ia=', ia, &
               ' fx=' // TRIM(k3_token(f1(1, ia, is))) // &
               ' fy=' // TRIM(k3_token(f1(2, ia, is))) // &
               ' fz=' // TRIM(k3_token(f1(3, ia, is)))
        END DO
      END DO
    END IF
    DEALLOCATE(f0, f1)
  END SUBROUTINE k3_ewald

  SUBROUTINE k3_write_vals(tag, values, n)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: tag
    REAL(dp), INTENT(IN) :: values(*)
    INTEGER, INTENT(IN) :: n
    INTEGER :: i
    DO i = 1, n
      WRITE(6, '(A)') TRIM(tag) // ' ' // TRIM(k3_token(values(i)))
    END DO
  END SUBROUTINE k3_write_vals

  FUNCTION k3_token(value) RESULT(token)
    REAL(dp), INTENT(IN) :: value
    CHARACTER(LEN=24) :: token
    WRITE(token, '(ES24.16)') value
    token = ADJUSTL(token)
  END FUNCTION k3_token

END MODULE k3_checks
