! -----------------------------------------------------------------------------
! K2 acceptance checks. Called from initialize only when AMDKIIT_K2_CHECKS
! is set, and only on the k path. The Gamma path never enters this module.
!
! Purpose
!   Print the lines read by regtest/k2_check.py.
!   herm   — |<a|Hb> - conj(<b|Ha>)| / max(|<a|Hb>|,|<b|Ha>|)
!   gamma  — k = 0, conjugate-symmetric vector, compare with apply_H
!   nofold — full spectra at the two k points of the input
!   dav    — lowest bands of the Python Gaussian, nonlocal D set aside
!
! Public routines
!   k2_run_checks
!
! Spec sections: 8 (K2-a through K2-d), 5.2, 5.3, 5.4, 5.7.
! -----------------------------------------------------------------------------
MODULE k2_checks
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: k2_run_checks

  REAL(dp), PARAMETER :: v0_gauss = -1.0_dp
  REAL(dp), PARAMETER :: alpha_gauss = 0.5_dp
  INTEGER, PARAMETER :: n_dav = 4

CONTAINS

  SUBROUTINE k2_run_checks()
    USE pseudopotential_k, ONLY: build_twnl_k
    IMPLICIT NONE
    CHARACTER(LEN=32) :: which
    INTEGER :: length, status

    CALL GET_ENVIRONMENT_VARIABLE('AMDKIIT_K2_CHECKS', which, length, status)
    IF (status /= 0 .OR. length < 1) RETURN
    which = ADJUSTL(which)
    CALL build_twnl_k()
    IF (which == 'herm') THEN
      CALL k2_herm()
    ELSE IF (which == 'gamma') THEN
      CALL k2_gamma()
    ELSE IF (which == 'nofold') THEN
      CALL k2_nofold()
    ELSE IF (which == 'dav') THEN
      CALL k2_dav()
    END IF
  END SUBROUTINE k2_run_checks

  SUBROUTINE k2_herm()
    USE kpoint_types, ONLY: ngk_l, ngkx_l, nkpt
    USE apply_h_k_mod, ONLY: apply_H_k
    USE linalg_k, ONLY: k_lagrange, k_orthonormalize, k_overlap
    USE parallel_env, ONLY: ionode
    IMPLICIT NONE
    INTEGER, PARAMETER :: nblock = 3
    INTEGER :: m, nloc, ii, jj
    REAL(dp) :: rel, orth, herm_l
    COMPLEX(dp) :: dab, dba, diff
    COMPLEX(dp), ALLOCATABLE :: a(:, :), b(:, :), ha(:, :), hb(:, :), s1(:, :)
    COMPLEX(dp), ALLOCATABLE :: block(:, :), hblock(:, :), lambda(:, :), s(:, :)

    IF (nkpt < 1) RETURN
    nloc = ngk_l(1)
    ALLOCATE(a(ngkx_l, 1), b(ngkx_l, 1), ha(ngkx_l, 1), hb(ngkx_l, 1))
    ALLOCATE(s1(1, 1))
    a = (0.0_dp, 0.0_dp)
    b = (0.0_dp, 0.0_dp)
    DO m = 1, nloc
      a(m, 1) = CMPLX(COS(0.17_dp * m), SIN(0.11_dp * m), KIND=dp)
      b(m, 1) = CMPLX(SIN(0.13_dp * m), COS(0.19_dp * m), KIND=dp)
    END DO
    CALL k_overlap(nloc, ngkx_l, 1, a, 1, a, s1, 1)
    IF (REAL(s1(1, 1), dp) > 0.0_dp) a = a / SQRT(REAL(s1(1, 1), dp))
    CALL k_overlap(nloc, ngkx_l, 1, b, 1, b, s1, 1)
    IF (REAL(s1(1, 1), dp) > 0.0_dp) b = b / SQRT(REAL(s1(1, 1), dp))
    CALL apply_H_k(1, 1, 1, a, ha)
    CALL apply_H_k(1, 1, 1, b, hb)
    CALL k_overlap(nloc, ngkx_l, 1, a, 1, hb, s1, 1)
    dab = s1(1, 1)
    CALL k_overlap(nloc, ngkx_l, 1, b, 1, ha, s1, 1)
    dba = s1(1, 1)
    rel = ABS(dab - CONJG(dba)) / MAX(ABS(dab), ABS(dba), TINY(1.0_dp))
    IF (ionode) THEN
      WRITE(6, '(A)') 'K2_HERM rel=' // TRIM(k2_token(rel))
      FLUSH(6)
    END IF

    ALLOCATE(block(ngkx_l, nblock), hblock(ngkx_l, nblock), lambda(nblock, nblock))
    block = (0.0_dp, 0.0_dp)
    DO m = 1, nloc
      block(m, 1) = a(m, 1)
      block(m, 2) = b(m, 1)
      block(m, 3) = CMPLX(COS(0.23_dp * m), SIN(0.29_dp * m), KIND=dp)
    END DO
    CALL k_orthonormalize(nloc, ngkx_l, nblock, block)
    ALLOCATE(s(nblock, nblock))
    CALL k_overlap(nloc, ngkx_l, nblock, block, nblock, block, s, nblock)
    orth = 0.0_dp
    DO jj = 1, nblock
      DO ii = 1, nblock
        diff = s(ii, jj)
        IF (ii == jj) diff = diff - (1.0_dp, 0.0_dp)
        orth = MAX(orth, ABS(diff))
      END DO
    END DO
    CALL apply_H_k(1, 1, nblock, block, hblock)
    CALL k_lagrange(nloc, ngkx_l, nblock, block, hblock, lambda)
    herm_l = 0.0_dp
    DO jj = 1, nblock
      DO ii = 1, nblock
        herm_l = MAX(herm_l, ABS(lambda(ii, jj) - CONJG(lambda(jj, ii))))
      END DO
    END DO
    IF (ionode) THEN
      WRITE(6, '(A)') 'K2_ORTHO max_abs=' // TRIM(k2_token(orth))
      WRITE(6, '(A)') 'K2_LAMBDA max_abs=' // TRIM(k2_token(herm_l))
      FLUSH(6)
    END IF
    DEALLOCATE(a, b, ha, hb, s1, s, block, hblock, lambda)
  END SUBROUTINE k2_herm

  SUBROUTINE k2_gamma()
    USE cell_types, ONLY: g0_stat, ngpw_l
    USE kpoint_types, ONLY: igk, ngk_l, ngkx_l, xk
    USE apply_h_mod, ONLY: apply_H
    USE apply_h_k_mod, ONLY: apply_H_k
    USE mympi, ONLY: MPI_GlobMaxR2s
    USE parallel_env, ONLY: ionode
    IMPLICIT NONE
    INTEGER :: ig, m, slot
    REAL(dp) :: err, knorm
    COMPLEX(dp), ALLOCATABLE :: cg(:, :), ck(:, :), hg(:, :), hk(:, :)

    knorm = DOT_PRODUCT(xk(:, 1), xk(:, 1))
    IF (knorm > 1.0e-16_dp) THEN
      IF (ionode) WRITE(6, '(A)') 'K2_GAMMA: this check requires k = 0'
      STOP
    END IF
    ALLOCATE(cg(ngpw_l, 1), hg(ngpw_l, 1), ck(ngkx_l, 1), hk(ngkx_l, 1))
    cg = (0.0_dp, 0.0_dp)
    ck = (0.0_dp, 0.0_dp)
    DO ig = 1, ngpw_l
      cg(ig, 1) = CMPLX(COS(0.37_dp * ig), SIN(0.19_dp * ig), KIND=dp)
    END DO
    IF (g0_stat .AND. ngpw_l >= 1) cg(1, 1) = CMPLX(REAL(cg(1, 1), dp), 0.0_dp, KIND=dp)
    DO m = 1, ngk_l(1)
      slot = igk(m, 1)
      IF (slot <= ngpw_l) THEN
        ck(m, 1) = cg(slot, 1)
      ELSE
        ck(m, 1) = CONJG(cg(slot - ngpw_l, 1))
      END IF
    END DO
    CALL apply_H(1, cg, hg)
    CALL apply_H_k(1, 1, 1, ck, hk)
    err = 0.0_dp
    DO m = 1, ngk_l(1)
      slot = igk(m, 1)
      IF (slot <= ngpw_l) THEN
        err = MAX(err, ABS(hk(m, 1) - hg(slot, 1)))
      ELSE
        err = MAX(err, ABS(hk(m, 1) - CONJG(hg(slot - ngpw_l, 1))))
      END IF
    END DO
    CALL MPI_GlobMaxR2s(err)
    IF (ionode) THEN
      WRITE(6, '(A)') 'K2_GAMMA max_abs=' // TRIM(k2_token(err))
      FLUSH(6)
    END IF
    DEALLOCATE(cg, ck, hg, hk)
  END SUBROUTINE k2_gamma

  SUBROUTINE k2_nofold()
    USE kpoint_types, ONLY: nkpt
    USE parallel_env, ONLY: ionode
    IMPLICIT NONE
    INTEGER :: ik
    INTEGER :: nglob
    REAL(dp), ALLOCATABLE :: eps(:)

    IF (nkpt /= 2) THEN
      IF (ionode) WRITE(6, '(A)') 'K2_SHIFT: the nofold check needs two k points'
      STOP
    END IF
    DO ik = 1, 2
      CALL k2_spectrum(ik, eps, nglob)
      IF (ionode) THEN
        WRITE(6, '(A,I0,A,I0)') 'K2_SHIFT ik=', ik, ' n=', nglob
        CALL k2_write_vals('K2_SHIFT_VAL', eps, nglob)
        FLUSH(6)
      END IF
      DEALLOCATE(eps)
    END DO
  END SUBROUTINE k2_nofold

  SUBROUTINE k2_dav()
    USE cell_types, ONLY: Gcutoff, twopibya2
    USE kpoint_types, ONLY: hgk, ngk_l, ngkx_l, nkpt
    USE apply_h_k_mod, ONLY: apply_H_k_iface, k_apply_ik, k_apply_ispin
    USE davidson_solver, ONLY: davidson_solve_k
    USE ions_types, ONLY: hlsg, wsg
    USE parallel_env, ONLY: ionode
    IMPLICIT NONE
    INTEGER :: ik, m, nloc, n_hpsi, n_notconv, n_iter
    REAL(dp) :: outside
    REAL(dp), ALLOCATABLE :: kin(:), h_diag(:), eps(:)
    COMPLEX(dp), ALLOCATABLE :: psi(:, :)
    REAL(dp), ALLOCATABLE :: wsg_save(:, :)
    REAL(dp), ALLOCATABLE :: hlsg_save(:, :, :, :)

    IF (nkpt /= 2) THEN
      IF (ionode) WRITE(6, '(A)') 'K2_DAV: the reference check needs two k points'
      STOP
    END IF
    DO ik = 1, 2
      outside = k2_pair_g2(ik)
      IF (ionode) THEN
        WRITE(6, '(A)') 'K2_GDIFF max=' // TRIM(k2_token(outside)) // &
             ' gcut_rho=' // TRIM(k2_token(Gcutoff%rho))
        FLUSH(6)
      END IF
      IF (outside >= Gcutoff%rho) THEN
        IF (ionode) WRITE(6, '(A)') &
             'K2_DAV: a basis difference G_i-G_j lies outside the density sphere'
        STOP
      END IF
    END DO

    CALL k2_install_gaussian()
    ALLOCATE(wsg_save(SIZE(wsg, 1), SIZE(wsg, 2)))
    ALLOCATE(hlsg_save(SIZE(hlsg, 1), SIZE(hlsg, 2), SIZE(hlsg, 3), SIZE(hlsg, 4)))
    wsg_save = wsg
    hlsg_save = hlsg
    wsg = 0.0_dp
    hlsg = 0.0_dp
    k_apply_ispin = 1

    DO ik = 1, 2
      nloc = ngk_l(ik)
      k_apply_ik = ik
      ALLOCATE(kin(nloc), h_diag(nloc), eps(n_dav), psi(ngkx_l, n_dav))
      psi = (0.0_dp, 0.0_dp)
      DO m = 1, nloc
        kin(m) = 0.5_dp * twopibya2 * hgk(m, ik)
        psi(m, 1) = CMPLX(COS(0.17_dp * m), SIN(0.11_dp * m), KIND=dp) / (1.0_dp + kin(m))
        psi(m, 2) = CMPLX(SIN(0.13_dp * m), COS(0.19_dp * m), KIND=dp) / (1.0_dp + kin(m))
        psi(m, 3) = CMPLX(COS(0.23_dp * m), SIN(0.29_dp * m), KIND=dp) / (1.0_dp + kin(m))
        psi(m, 4) = CMPLX(SIN(0.31_dp * m), COS(0.07_dp * m), KIND=dp) / (1.0_dp + kin(m))
      END DO
      h_diag = kin
      CALL davidson_solve_k(nloc, ngkx_l, n_dav, n_dav, psi, eps, h_diag, kin, &
           1.0e-12_dp, 8, 200, 'tpa', apply_H_k_iface, n_hpsi, n_notconv, n_iter)
      IF (ionode) THEN
        WRITE(6, '(A,I0,A,I0,A,I0)') 'K2_DAV_ITER ik=', ik, &
             ' notconv=', n_notconv, ' iter=', n_iter
        WRITE(6, '(A,I0,A,I0)') 'K2_DAV ik=', ik, ' nb=', n_dav
        CALL k2_write_vals('K2_DAV_VAL', eps, n_dav)
        FLUSH(6)
      END IF
      DEALLOCATE(kin, h_diag, eps, psi)
    END DO
    wsg = wsg_save
    hlsg = hlsg_save
    DEALLOCATE(wsg_save, hlsg_save)
  END SUBROUTINE k2_dav

  ! Largest |G_i-G_j|^2 over the active basis of ik, code units.
  FUNCTION k2_pair_g2(ik) RESULT(gmax)
    USE cell_types, ONLY: gvec, ngpw_l
    USE kpoint_types, ONLY: igk, ngk, ngk_l
    USE mympi, ONLY: MPI_Concat, MPI_GlobMaxR2s, MPI_GlobSumR2
    USE parallel_env, ONLY: icpu, ncpu
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik
    REAL(dp) :: gmax
    INTEGER :: nglob, nloc, m, i, j, offset, cnt(1)
    INTEGER, ALLOCATABLE :: counts(:)
    REAL(dp) :: d(3), d2
    REAL(dp), ALLOCATABLE :: gloc(:), gall(:)

    nglob = ngk(ik)
    nloc = ngk_l(ik)
    ALLOCATE(counts(ncpu))
    cnt(1) = nloc
    CALL MPI_Concat(cnt, counts, 1)
    offset = 0
    DO i = 1, icpu - 1
      offset = offset + counts(i)
    END DO
    ALLOCATE(gloc(3 * nglob), gall(3 * nglob))
    gloc = 0.0_dp
    DO m = 1, nloc
      d = k2_g_of_slot(igk(m, ik), ngpw_l, gvec)
      gloc(3 * (offset + m - 1) + 1) = d(1)
      gloc(3 * (offset + m - 1) + 2) = d(2)
      gloc(3 * (offset + m - 1) + 3) = d(3)
    END DO
    gall = gloc
    CALL MPI_GlobSumR2(gall, 3 * nglob)
    gmax = 0.0_dp
    DO j = 1, nglob
      DO i = j, nglob
        d(1) = gall(3 * (i - 1) + 1) - gall(3 * (j - 1) + 1)
        d(2) = gall(3 * (i - 1) + 2) - gall(3 * (j - 1) + 2)
        d(3) = gall(3 * (i - 1) + 3) - gall(3 * (j - 1) + 3)
        d2 = DOT_PRODUCT(d, d)
        IF (d2 > gmax) gmax = d2
      END DO
    END DO
    CALL MPI_GlobMaxR2s(gmax)
    DEALLOCATE(counts, gloc, gall)
  END FUNCTION k2_pair_g2

  SUBROUTINE k2_install_gaussian()
    USE constants, ONLY: pi
    USE cell_types, ONLY: cell_volume, g0_stat, gvec, ngrho_l, NNR1, twopibya
    USE electronic_state, ONLY: V_POT
    USE fft_maps, ONLY: map_grid1d_m, map_grid1d_p, max_fft
    USE fft_interface, ONLY: fft_backward
    IMPLICIT NONE
    COMPLEX(dp), POINTER :: work(:)
    INTEGER :: ig, ir
    REAL(dp) :: q(3), q2, pref
    COMPLEX(dp) :: vg

    ALLOCATE(work(max_fft))
    work = (0.0_dp, 0.0_dp)
    DO ig = 1, ngrho_l
      q = twopibya * gvec(:, ig)
      q2 = DOT_PRODUCT(q, q)
      pref = v0_gauss * (pi / alpha_gauss)**1.5_dp * EXP(-q2 / (4.0_dp * alpha_gauss)) &
           / cell_volume
      vg = CMPLX(pref, 0.0_dp, KIND=dp)
      work(map_grid1d_p(ig)) = vg
      work(map_grid1d_m(ig)) = CONJG(vg)
    END DO
    IF (g0_stat .AND. ngrho_l >= 1) work(map_grid1d_p(1)) = work(map_grid1d_p(1))
    CALL fft_backward(work)
    DO ir = 1, NNR1
      V_POT(ir, 1) = REAL(work(ir), dp)
    END DO
    DEALLOCATE(work)
  END SUBROUTINE k2_install_gaussian

  SUBROUTINE k2_spectrum(ik, eps, nglob)
    USE kpoint_types, ONLY: ngk, ngk_l, ngkx_l
    USE apply_h_k_mod, ONLY: apply_H_k
    USE mympi, ONLY: MPI_Concat, MPI_GlobSumC2, MPI_RBcast
    USE parallel_env, ONLY: icpu, ionode, ncpu
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: eps(:)
    INTEGER, INTENT(OUT) :: nglob
    INTEGER :: nloc, j, m, offset, info, i, cnt(1)
    INTEGER, ALLOCATABLE :: counts(:)
    COMPLEX(dp), ALLOCATABLE :: psi(:, :), hpsi(:, :), column(:), hmat(:, :)
    COMPLEX(dp), ALLOCATABLE :: work(:)
    REAL(dp), ALLOCATABLE :: rwork(:)
    INTEGER :: lwork

    nglob = ngk(ik)
    nloc = ngk_l(ik)
    ALLOCATE(eps(nglob))
    eps = 0.0_dp
    ALLOCATE(counts(ncpu), psi(ngkx_l, 1), hpsi(ngkx_l, 1), column(nglob))
    cnt(1) = nloc
    CALL MPI_Concat(cnt, counts, 1)
    offset = 0
    DO i = 1, icpu - 1
      offset = offset + counts(i)
    END DO
    IF (ionode) ALLOCATE(hmat(nglob, nglob))
    DO j = 1, nglob
      psi = (0.0_dp, 0.0_dp)
      IF (j > offset .AND. j <= offset + nloc) psi(j - offset, 1) = (1.0_dp, 0.0_dp)
      CALL apply_H_k(ik, 1, 1, psi, hpsi)
      column = (0.0_dp, 0.0_dp)
      DO m = 1, nloc
        column(offset + m) = hpsi(m, 1)
      END DO
      CALL MPI_GlobSumC2(column, nglob)
      IF (ionode) hmat(:, j) = column
    END DO
    info = 0
    IF (ionode) THEN
      lwork = -1
      ALLOCATE(work(1), rwork(MAX(1, 3 * nglob - 2)))
      CALL ZHEEV('N', 'U', nglob, hmat, nglob, eps, work, lwork, rwork, info)
      lwork = MAX(2 * nglob, INT(REAL(work(1), dp)))
      DEALLOCATE(work)
      ALLOCATE(work(lwork))
      CALL ZHEEV('N', 'U', nglob, hmat, nglob, eps, work, lwork, rwork, info)
      DEALLOCATE(work, rwork, hmat)
    END IF
    CALL MPI_IBcast_info(info)
    IF (info /= 0) THEN
      IF (ionode) WRITE(6, '(A,I0)') 'K2_SHIFT: ZHEEV info=', info
      STOP
    END IF
    CALL MPI_RBcast(eps, nglob)
    DEALLOCATE(counts, psi, hpsi, column)
  END SUBROUTINE k2_spectrum

  SUBROUTINE MPI_IBcast_info(info)
    USE mympi, ONLY: MPI_IBcast
    IMPLICIT NONE
    INTEGER, INTENT(INOUT) :: info
    INTEGER :: buf(1)
    buf(1) = info
    CALL MPI_IBcast(buf, 1)
    info = buf(1)
  END SUBROUTINE MPI_IBcast_info

  SUBROUTINE k2_write_vals(tag, values, n)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: tag
    REAL(dp), INTENT(IN) :: values(*)
    INTEGER, INTENT(IN) :: n
    INTEGER :: i
    DO i = 1, n
      WRITE(6, '(A)') TRIM(tag) // ' ' // TRIM(k2_token(values(i)))
    END DO
  END SUBROUTINE k2_write_vals

  FUNCTION k2_token(value) RESULT(token)
    REAL(dp), INTENT(IN) :: value
    CHARACTER(LEN=24) :: token
    WRITE(token, '(ES24.16)') value
    token = ADJUSTL(token)
  END FUNCTION k2_token

  FUNCTION k2_g_of_slot(slot, ngpw_l_in, gvec) RESULT(g)
    INTEGER, INTENT(IN) :: slot, ngpw_l_in
    REAL(dp), INTENT(IN) :: gvec(3, *)
    REAL(dp) :: g(3)
    IF (slot <= ngpw_l_in) THEN
      g = gvec(:, slot)
    ELSE
      g = -gvec(:, slot - ngpw_l_in)
    END IF
  END FUNCTION k2_g_of_slot

END MODULE k2_checks
