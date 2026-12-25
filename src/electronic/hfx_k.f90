! -----------------------------------------------------------------------------
! K6 exact exchange on the k path. No ACE.
!
! Purpose
!   Coulomb kernel on the q mesh (Appendix B) and the same-spin exchange
!   operator of section 5.8. A LIST with more than one k uses v_k(0) from
!   that appendix. One complex orbital per FFT. No packing, no factor 2,
!   no clean_g0_imag.
!
! Public routines
!   hfx_build_kernel_k — v(0) and the one-point identity with hfx_scgx
!   e_hfx_k            — H_x|psi> and ehfx
!   hfx_apply_empty    — H_x on the empty minimizer bands (5.14)
!
! Spec sections: D4, 5.8, 5.14, Appendix B, section 8 K6.
! -----------------------------------------------------------------------------
MODULE hfx_k
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: hfx_build_kernel_k, e_hfx_k, hfx_apply_empty, hfx_kernel_reset_k, &
       hfx_k_stress_take

  ! Corrected kernel at q+G = 0. Not divided by N_q (5.8 puts w_q outside).
  ! On a LIST with more than one k, v0_k(ik) replaces v0. The mesh path
  ! leaves list_kernel false and does not read v0_k.
  REAL(dp) :: v0 = 0.0_dp
  REAL(dp), ALLOCATABLE :: v0_k(:)
  LOGICAL :: list_kernel = .FALSE.
  LOGICAL :: kernel_ready = .FALSE.
  LOGICAL :: pairs_reported = .FALSE.
  ! Stress accumulators, before the cell_volume factor. hfx_kst is the
  ! q+G /= 0 part of sum X dv. hfx_x0 is the weight of the mesh v(0).
  ! hfx_x0_k(ik) is the weight of the list kernel v_k(0).
  REAL(dp) :: hfx_kst(3, 3) = 0.0_dp
  REAL(dp) :: hfx_x0 = 0.0_dp
  REAL(dp), ALLOCATABLE :: hfx_x0_k(:)

CONTAINS

  !==========================================================================
  ! hfx_build_kernel_k
  !--------------------------------------------------------------------------
  ! Purpose: the q = 0 element of the exchange kernel, and the sum that
  !   fixes it on a uniform mesh. Nonzero G at q = 0 is 4*pi/|G|^2 from hg,
  !   computed where it is used, so it is not stored.
  ! Equation (Appendix B): for one q the eight statements of
  !   hfx_build_coulomb_kernel, then v(0) = -0.5*div. On N_q points the
  !   sum S gains every q /= 0 and both hemispheres, and the integral term
  !   is multiplied by N_q. QMESH, when coarser than the k mesh, is that
  !   N_q. The k mesh itself is the sum when QMESH is absent or equal.
  !   A LIST with nkpt > 1 uses hfx_build_kernel_list instead. One list
  !   point stays on these eight statements.
  ! Arguments: none. Sets v0.
  ! Parallelisation: each rank sums its local density G vectors, then one
  !   MPI sum. The q mesh is built the same way on every rank.
  ! Spec section: D4, Appendix B.
  !==========================================================================
  SUBROUTINE hfx_build_kernel_k()
    USE cell_types, ONLY: b_cell, cell_volume, cutoff, g0_stat, gvec, hg, ngrho_l, &
         twopibya2
    USE constants, ONLY: fourpi
    USE kpoint_types, ONLY: kpt_from_list, kpt_mesh, nk_full, nkpt, qmesh, qmesh_coarse
    USE kpoints, ONLY: kpt_fold_one
    USE mympi, ONLY: MPI_GlobSumR2s
    IMPLICIT NONE
    INTEGER :: ig, iq, j1, j2, j3, n1, n2, n3, nq
    REAL(dp) :: aa, alpha, div, extra, qcart(3), qf(3), qf_out(3), gv(3)

    IF (kernel_ready) RETURN
    IF (.NOT. ASSOCIATED(hg) .OR. .NOT. ASSOCIATED(gvec)) THEN
      WRITE(6, '(A)') 'hfx_build_kernel_k: density G list is not set'
      STOP
    END IF
    IF (kpt_from_list .AND. nkpt > 1) THEN
      CALL hfx_build_kernel_list()
      RETURN
    END IF

    nq = 1
    IF (.NOT. kpt_from_list) THEN
      nq = kpt_mesh(1) * kpt_mesh(2) * kpt_mesh(3)
      ! N_q of the k mesh is the full mesh. After time reversal nkpt is the
      ! stored count. A coarser QMESH replaces N_q after this check.
      IF (nq /= nk_full) THEN
        WRITE(6, '(A)') 'hfx_build_kernel_k: mesh size differs from the full mesh'
        STOP
      END IF
    END IF
    n1 = kpt_mesh(1)
    n2 = kpt_mesh(2)
    n3 = kpt_mesh(3)
    IF (qmesh_coarse) THEN
      n1 = qmesh(1)
      n2 = qmesh(2)
      n3 = qmesh(3)
      nq = n1 * n2 * n3
    END IF

    ! Same statements as hfx_build_coulomb_kernel, through v(0) = -0.5*div.
    ! alpha is overwritten in place. extra is added only for N_q > 1, after
    ! the half-sphere doubling and before the 2*fourpi/twopibya2 factor.
    alpha = 10.0_dp * twopibya2 / cutoff%pw
    div = 0.0_dp
    DO ig = 1, ngrho_l
      IF (hg(ig) > 1.0e-8_dp) THEN
        div = div + EXP(-alpha * hg(ig)) / hg(ig)
      ELSE
        div = div - alpha
      END IF
    END DO

    extra = 0.0_dp
    IF (nq > 1) THEN
      iq = 0
      DO j3 = 0, n3 - 1
        DO j2 = 0, n2 - 1
          DO j1 = 0, n1 - 1
            iq = iq + 1
            qf(1) = REAL(j1, dp) / REAL(n1, dp)
            qf(2) = REAL(j2, dp) / REAL(n2, dp)
            qf(3) = REAL(j3, dp) / REAL(n3, dp)
            CALL kpt_fold_one(qf, b_cell, .TRUE., qf_out, qcart)
            IF (DOT_PRODUCT(qcart, qcart) <= 1.0e-18_dp) CYCLE
            DO ig = 1, ngrho_l
              IF (g0_stat .AND. ig == 1) THEN
                gv = qcart
                CALL hfx_add_chi(alpha, gv, extra)
              ELSE
                gv = qcart + gvec(1:3, ig)
                CALL hfx_add_chi(alpha, gv, extra)
                gv = qcart - gvec(1:3, ig)
                CALL hfx_add_chi(alpha, gv, extra)
              END IF
            END DO
          END DO
        END DO
      END DO
      IF (iq /= nq) THEN
        WRITE(6, '(A)') 'hfx_build_kernel_k: q mesh count differs from N_q'
        STOP
      END IF
    END IF

    CALL MPI_GlobSumR2s(div)
    IF (nq > 1) CALL MPI_GlobSumR2s(extra)
    div = 2.0_dp * div + alpha
    IF (nq > 1) div = div + extra
    alpha = alpha / twopibya2
    div = div * 2.0_dp * fourpi / twopibya2
    aa = 1.0_dp / SQRT(alpha * 0.25_dp * fourpi)
    IF (nq == 1) THEN
      div = div - 2.0_dp * cell_volume * aa
    ELSE
      div = div - REAL(nq, dp) * 2.0_dp * cell_volume * aa
    END IF
    v0 = -0.5_dp * div
    list_kernel = .FALSE.
    kernel_ready = .TRUE.
    CALL hfx_kernel_check()
  END SUBROUTINE hfx_build_kernel_k

  ! Mark the k-point Coulomb kernel as old. The next exchange evaluation rebuilds it.
  SUBROUTINE hfx_kernel_reset_k()
    kernel_ready = .FALSE.
  END SUBROUTINE hfx_kernel_reset_k

  !==========================================================================
  ! hfx_build_kernel_list
  !--------------------------------------------------------------------------
  ! Purpose: v_k(0) for every point of a k list with more than one point.
  ! Equation (Appendix B): the q = 0 piece is the eight Gamma statements.
  !   For each stored k, every other list point adds (w_q/w_k) times the
  !   chi sum of the shortest q = k-k', both hemispheres. The integral term
  !   is multiplied by 1/w_k. v_k(0) = -0.5*div_k and is not divided again.
  !   Equal weights on a uniform mesh recover the mesh v(0).
  ! Arguments: none. Sets v0_k(nkpt) and list_kernel.
  ! Parallelisation: each rank sums its local density G vectors, then one
  !   MPI sum of v0's running extra(nkpt). The list is the same on every rank.
  ! Spec section: D4, Appendix B.
  !==========================================================================
  SUBROUTINE hfx_build_kernel_list()
    USE cell_types, ONLY: b_cell, cell_volume, cutoff, g0_stat, gvec, hg, ngrho_l, &
         twopibya2
    USE constants, ONLY: fourpi
    USE kpoint_types, ONLY: nkpt, wk, xk
    USE kpoints, ONLY: kpt_cart_to_crystal, kpt_fold_one
    USE mympi, ONLY: MPI_GlobSumR2, MPI_GlobSumR2s
    USE parallel_env, ONLY: ionode
    IMPLICIT NONE
    INTEGER :: ig, ik, iq
    REAL(dp) :: aa, alpha, div, divk, ratio, s_gamma, spread, term
    REAL(dp) :: qcart(3), qf(3), qf_out(3), qraw(3), gv(3)
    REAL(dp), ALLOCATABLE :: extra(:)

    alpha = 10.0_dp * twopibya2 / cutoff%pw
    div = 0.0_dp
    DO ig = 1, ngrho_l
      IF (hg(ig) > 1.0e-8_dp) THEN
        div = div + EXP(-alpha * hg(ig)) / hg(ig)
      ELSE
        div = div - alpha
      END IF
    END DO
    CALL MPI_GlobSumR2s(div)
    s_gamma = 2.0_dp * div + alpha

    ALLOCATE(extra(nkpt))
    extra = 0.0_dp
    DO ik = 1, nkpt
      IF (wk(ik) <= 0.0_dp) THEN
        WRITE(6, '(A)') 'hfx_build_kernel_k: list weight is not positive'
        STOP
      END IF
      DO iq = 1, nkpt
        IF (iq == ik) CYCLE
        qraw = xk(1:3, ik) - xk(1:3, iq)
        CALL kpt_cart_to_crystal(b_cell, qraw, qf)
        CALL kpt_fold_one(qf, b_cell, .TRUE., qf_out, qcart)
        IF (DOT_PRODUCT(qcart, qcart) <= 1.0e-18_dp) THEN
          WRITE(6, '(A)') 'hfx_build_kernel_k: LIST has two k points at the same vector'
          STOP
        END IF
        ratio = wk(iq) / wk(ik)
        term = 0.0_dp
        DO ig = 1, ngrho_l
          IF (g0_stat .AND. ig == 1) THEN
            gv = qcart
            CALL hfx_add_chi(alpha, gv, term)
          ELSE
            gv = qcart + gvec(1:3, ig)
            CALL hfx_add_chi(alpha, gv, term)
            gv = qcart - gvec(1:3, ig)
            CALL hfx_add_chi(alpha, gv, term)
          END IF
        END DO
        extra(ik) = extra(ik) + ratio * term
      END DO
    END DO
    CALL MPI_GlobSumR2(extra, nkpt)

    alpha = alpha / twopibya2
    aa = 1.0_dp / SQRT(alpha * 0.25_dp * fourpi)
    IF (ALLOCATED(v0_k)) DEALLOCATE(v0_k)
    ALLOCATE(v0_k(nkpt))
    DO ik = 1, nkpt
      divk = (s_gamma + extra(ik)) * 2.0_dp * fourpi / twopibya2
      divk = divk - (1.0_dp / wk(ik)) * 2.0_dp * cell_volume * aa
      v0_k(ik) = -0.5_dp * divk
    END DO
    DEALLOCATE(extra)
    list_kernel = .TRUE.
    kernel_ready = .TRUE.
    spread = MAXVAL(v0_k) - MINVAL(v0_k)
    IF (ionode) WRITE(6, '(A,I0,A,ES24.16)') 'K6_LIST nk=', nkpt, ' dv0=', spread
  END SUBROUTINE hfx_build_kernel_list

  !==========================================================================
  ! hfx_add_chi
  !--------------------------------------------------------------------------
  ! Purpose: one term of the auxiliary sum, exp(-alpha*|k|^2)/|k|^2.
  ! Equation: Appendix B, the sum inside S for q /= 0. |k|^2 is in (2*pi/a)^2.
  ! Arguments:
  !   alpha    intent(in)     alpha_code, before it is divided by twopibya2
  !   g(3)     intent(in)     q+G or q-G, Cartesian, units 2*pi/a
  !   extra    intent(inout)  running sum
  ! Parallelisation: none.
  ! Spec section: Appendix B.
  !==========================================================================
  SUBROUTINE hfx_add_chi(alpha, g, extra)
    IMPLICIT NONE
    REAL(dp), INTENT(IN) :: alpha, g(3)
    REAL(dp), INTENT(INOUT) :: extra
    REAL(dp) :: gsq

    gsq = DOT_PRODUCT(g, g)
    IF (gsq <= 1.0e-8_dp) THEN
      WRITE(6, '(A)') 'hfx_build_kernel_k: q+G is zero for q /= 0'
      STOP
    END IF
    extra = extra + EXP(-alpha * gsq) / gsq
  END SUBROUTINE hfx_add_chi

  !==========================================================================
  ! hfx_kernel_check
  !--------------------------------------------------------------------------
  ! Purpose: compare the one-point kernel with hfx_scgx. Prints only when
  !   AMDKIIT_K6_KERNEL=1. A mesh with N_q > 1 is not this comparison.
  ! Equation: max |v(q=0,G) - hfx_scgx(G)|. Tolerance 0 (K6-a).
  ! Arguments: none.
  ! Parallelisation: local maximum, then MPI maximum. ionode prints.
  ! Spec section: K6-a, Appendix B.
  !==========================================================================
  SUBROUTINE hfx_kernel_check()
    USE cell_types, ONLY: g0_stat, hg, ngrho_l, twopibya2
    USE constants, ONLY: fourpi
    USE kpoint_types, ONLY: kpt_from_list, nkpt
    USE parallel_env, ONLY: ionode
    USE total_energy, ONLY: hfx_copy_scgx
    USE mympi, ONLY: MPI_GlobMaxR2s
    IMPLICIT NONE
    CHARACTER(LEN=16) :: env
    INTEGER :: ig, length, nq, status
    REAL(dp) :: diff, err, g2
    REAL(dp), ALLOCATABLE :: vreal(:)

    CALL GET_ENVIRONMENT_VARIABLE('AMDKIIT_K6_KERNEL', env, length, status)
    IF (status /= 0 .OR. length < 1) RETURN
    IF (env(1:1) /= '1') RETURN

    nq = 1
    IF (.NOT. kpt_from_list) nq = nkpt
    IF (nq /= 1) THEN
      IF (ionode) WRITE(6, '(A,I0)') 'K6_KERNEL skipped nq=', nq
      RETURN
    END IF

    ALLOCATE(vreal(ngrho_l))
    CALL hfx_copy_scgx(ngrho_l, vreal)
    err = 0.0_dp
    DO ig = 1, ngrho_l
      IF (g0_stat .AND. ig == 1) THEN
        diff = ABS(v0 - vreal(ig))
      ELSE
        g2 = twopibya2 * hg(ig)
        diff = ABS(fourpi / g2 - vreal(ig))
      END IF
      err = MAX(err, diff)
    END DO
    DEALLOCATE(vreal)
    CALL MPI_GlobMaxR2s(err)
    IF (ionode) WRITE(6, '(A,ES24.16)') 'K6_KERNEL max_abs=', err
  END SUBROUTINE hfx_kernel_check

  !==========================================================================
  ! e_hfx_k
  !--------------------------------------------------------------------------
  ! Purpose: exact-exchange energy and H_x|psi> for every k and occupied band.
  ! Equation (5.8): rho = conj(u_jq)*u_ik / Omega on the density grid.
  !   Pair weight pfl * f_i * f_j, pfl = 0.25 closed shell and 0.5 open shell,
  !   times hfx_scale. Same-spin pairs only. An empty spin block is skipped.
  !   ehfx sums w_ik * w_iq * (the Gamma pair energy) and is multiplied by
  !   cell_volume. hx is the addition to apply_H_k. The dense FFT of
  !   vpot*u_j is multiplied by 2/f_i and by w_iq. The 2 is the full-sphere
  !   factor in hfx_get_dorb (map_p + map_m). Dividing by f_i makes
  !   dorb = -f_i*H reproduce the coefficient that routine subtracts.
  !   w_ik is not applied here (5.13).
  ! Arguments:
  !   hx(ngkx_l, nstate, nkpt)  intent(out)  H_x|psi>, padding rows 0
  ! Parallelisation: with one CP group, pair tasks are block-cyclic on
  !   cp_grp_id. That stride is 1, so the filter keeps every pair.
  !   With k pools (K8) each group does every pair of the k it owns, and
  !   the orbitals are allgathered into a temporary that is not written
  !   back to orb_k. ehfx is summed on the group (G-partial), then on
  !   cp_inter_grp. hx is summed on cp_inter_grp only when there is more
  !   than one group. A reduced mesh uses the full-mesh pairs of 5.8.
  !   A coarser QMESH uses those full-mesh orbitals and w_q = 1/N_q.
  ! Spec section: 5.8, D3, D6, K8, Appendix B.
  !==========================================================================
  SUBROUTINE e_hfx_k(hx)
    USE cell_types, ONLY: cell_volume
    USE electronic_state, ONLY: ehfx, hfx_scale, open_shell, n_el_down, n_el_up, nspin_den, &
         nstate, occ
    USE fft_maps, ONLY: max_fft
    USE kpoint_types, ONLY: orb_k, k_nempty, ngkx_l, nk_full, nkpt, qmesh_coarse, wk
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: cp_grp_id, cp_inter_grp, ionode, n_cp_grps
    USE mympi, ONLY: MPI_GlobSumC2, MPI_GlobSumR2s
    IMPLICIT NONE
    COMPLEX(dp), INTENT(OUT) :: hx(ngkx_l, nstate, nkpt)
    INTEGER :: i1, ii, ik, iq, ispin, jj, nblk, nspin, task
    INTEGER :: npair(2)
    REAL(dp) :: epair, fi, fj, pfl
    LOGICAL :: owned
    COMPLEX(dp), ALLOCATABLE :: uorb(:, :, :), c_full(:, :, :)
    COMPLEX(dp), POINTER :: work(:), pot(:)

  CALL tm_start(TM_E_HFX_K)   ! timing
    CALL hfx_build_kernel_k()
    CALL hfx_k_stress_zero()
    hx = (0.0_dp, 0.0_dp)
    ehfx = 0.0_dp
    npair = 0
    IF (open_shell) THEN
      pfl = 0.50_dp
    ELSE
      pfl = 0.25_dp
    END IF
    pfl = pfl * hfx_scale

    nspin = 1
    IF (open_shell .AND. nspin_den == 2) nspin = 2
    ALLOCATE(work(max_fft), pot(max_fft))

    DO ispin = 1, nspin
      IF (ispin == 2) THEN
        i1 = n_el_up + 1
        nblk = n_el_down
      ELSE IF (open_shell .AND. nspin_den == 2) THEN
        i1 = 1
        nblk = n_el_up
      ELSE
        i1 = 1
        ! Occupied columns only. Empty bands are appended (5.14) and are
        ! not pairs in ehfx. k_nempty = 0 leaves nblk = nstate.
        nblk = nstate - k_nempty
      END IF
      IF (nblk < 1) CYCLE

      ALLOCATE(uorb(max_fft, nblk, nkpt))
      IF (n_cp_grps > 1) THEN
        ! Temporary. Writing this sum back into orb_k would make the next
        ! density sum count every k n_cp_grps times.
        ALLOCATE(c_full(ngkx_l, nstate, nkpt))
        c_full = orb_k
        CALL MPI_GlobSumC2(c_full, ngkx_l * nstate * nkpt, cp_inter_grp)
        CALL hfx_cache_orbitals(i1, nblk, uorb, c_full)
        DEALLOCATE(c_full)
      ELSE
        CALL hfx_cache_orbitals(i1, nblk, uorb)
      END IF
      IF (qmesh_coarse) THEN
        CALL hfx_pairs_qmesh(i1, nblk, pfl, uorb, work, pot, hx, npair(ispin))
      ELSE IF (nk_full > nkpt) THEN
        CALL hfx_pairs_tr(i1, nblk, pfl, uorb, work, pot, hx, npair(ispin))
      ELSE
        task = 0
        DO ik = 1, nkpt
          owned = .TRUE.
          IF (n_cp_grps > 1) owned = k_pool_owns(ik)
          DO iq = 1, nkpt
            DO ii = 1, nblk
              fi = occ(i1 + ii - 1)
              IF (fi == 0.0_dp) CYCLE
              DO jj = 1, nblk
                fj = occ(i1 + jj - 1)
                IF (fj == 0.0_dp) CYCLE
                task = task + 1
                npair(ispin) = npair(ispin) + 1
                IF (.NOT. owned) CYCLE
                ! n_cp_grps = 1: MOD(task-1, 1) is 0, so this keeps every pair.
                IF (n_cp_grps <= 1) THEN
                  IF (MOD(task - 1, n_cp_grps) /= cp_grp_id) CYCLE
                END IF
                CALL hfx_one_pair(ik, iq, fi, fj, pfl, uorb(:, ii, ik), uorb(:, jj, iq), &
                     work, pot, hx(:, i1 + ii - 1, ik), epair, &
                     wpair=wk(ik) * wk(iq))
                ehfx = ehfx + wk(ik) * wk(iq) * epair
              END DO
            END DO
          END DO
        END DO
      END IF
      DEALLOCATE(uorb)
    END DO

    DEALLOCATE(work, pot)
    ehfx = ehfx * cell_volume
    CALL MPI_GlobSumR2s(ehfx)
    IF (n_cp_grps > 1) THEN
      CALL MPI_GlobSumR2s(ehfx, cp_inter_grp)
      CALL MPI_GlobSumC2(hx, ngkx_l * nstate * nkpt, cp_inter_grp)
    END IF

    IF (.NOT. pairs_reported) THEN
      IF (ionode) WRITE(6, '(A,I0,A,I0,A)') 'K6_PAIRS spin=1 n=', npair(1), &
           ' spin=2 n=', npair(2), ' cross=0'
      pairs_reported = .TRUE.
    END IF
  CALL tm_stop(TM_E_HFX_K)   ! timing
  END SUBROUTINE e_hfx_k

  !==========================================================================
  ! hfx_apply_empty
  !--------------------------------------------------------------------------
  ! Purpose: H_x on the empty minimizer bands. The Fock operator is built
  !   from the occupied orbitals only. ehfx is not changed.
  ! Equation (5.8, 5.14): the occupied addition is
  !   hx += w_q * (2/fi) * pot,  pot = -pfl*fi*fj * v * rho,
  !   which cancels fi and leaves hx += w_q * (-2*pfl*fj * v * rho).
  !   hfx_one_pair with fi = 1 executes that same product. The pair sum
  !   epair is discarded.
  ! Arguments:
  !   hx(ngkx_l, nstate, nkpt)  intent(out)  H_x|empty>, occupied columns 0
  ! Parallelisation: pairs are block-cyclic on cp_grp_id when there is one
  !   group, and owned-k pairs when there are k pools. hx is summed on
  !   cp_inter_grp when there is more than one group.
  !   A reduced mesh stops: the full-mesh empty-band operator is not built.
  ! Spec section: 5.8, 5.14, K8.
  !==========================================================================
  SUBROUTINE hfx_apply_empty(hx)
    USE electronic_state, ONLY: hfx_scale, open_shell, n_el_down, n_el_up, nspin_den, &
         nstate, occ
    USE fft_maps, ONLY: max_fft
    USE kpoint_types, ONLY: orb_k, k_nempty, kq_map, ngkx_l, nk_full, nkpt, nq_mesh, &
         qmesh_coarse
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: cp_grp_id, cp_inter_grp, n_cp_grps
    USE mympi, ONLY: MPI_GlobSumC2
    IMPLICIT NONE
    COMPLEX(dp), INTENT(OUT) :: hx(ngkx_l, nstate, nkpt)
    INTEGER :: i_occ, n_occ, i_empty, ii, ik, iq, ispin, jj, jq, nq_use, nspin, task
    REAL(dp) :: epair, fj, pfl, w_q
    LOGICAL :: owned
    COMPLEX(dp), ALLOCATABLE :: u_occ(:, :, :), u_empty(:, :, :), c_full(:, :, :)
    COMPLEX(dp), POINTER :: work(:), pot(:)

    hx = (0.0_dp, 0.0_dp)
    IF (k_nempty < 1 .OR. hfx_scale == 0.0_dp) RETURN
    IF (nk_full > nkpt) THEN
      WRITE(6, '(A)') 'hfx_apply_empty: time-reversal empty-band exchange is not implemented'
      STOP
    END IF
  CALL tm_start(TM_HFX_EMPTY)   ! timing
    CALL hfx_build_kernel_k()
    IF (open_shell) THEN
      pfl = 0.50_dp
    ELSE
      pfl = 0.25_dp
    END IF
    pfl = pfl * hfx_scale

    nspin = 1
    IF (open_shell .AND. nspin_den == 2) nspin = 2
    ALLOCATE(work(max_fft), pot(max_fft))
    DO ispin = 1, nspin
      CALL k_hfx_empty_range(ispin, i_occ, n_occ, i_empty)
      IF (n_occ < 1) CYCLE
      ALLOCATE(u_occ(max_fft, n_occ, nkpt), u_empty(max_fft, k_nempty, nkpt))
      IF (n_cp_grps > 1) THEN
        ALLOCATE(c_full(ngkx_l, nstate, nkpt))
        c_full = orb_k
        CALL MPI_GlobSumC2(c_full, ngkx_l * nstate * nkpt, cp_inter_grp)
        CALL hfx_cache_orbitals(i_occ, n_occ, u_occ, c_full)
        CALL hfx_cache_orbitals(i_empty, k_nempty, u_empty, c_full)
        DEALLOCATE(c_full)
      ELSE
        CALL hfx_cache_orbitals(i_occ, n_occ, u_occ)
        CALL hfx_cache_orbitals(i_empty, k_nempty, u_empty)
      END IF
      task = 0
      nq_use = nkpt
      w_q = 0.0_dp
      IF (qmesh_coarse) THEN
        nq_use = nq_mesh
        w_q = 1.0_dp / REAL(nq_mesh, dp)
      END IF
      DO ik = 1, nkpt
        owned = .TRUE.
        IF (n_cp_grps > 1) owned = k_pool_owns(ik)
        DO iq = 1, nq_use
          jq = iq
          IF (qmesh_coarse) jq = kq_map(ik, iq)
          DO ii = 1, k_nempty
            DO jj = 1, n_occ
              fj = occ(i_occ + jj - 1)
              IF (fj == 0.0_dp) CYCLE
              task = task + 1
              IF (.NOT. owned) CYCLE
              IF (n_cp_grps <= 1) THEN
                IF (MOD(task - 1, n_cp_grps) /= cp_grp_id) CYCLE
              END IF
              IF (qmesh_coarse) THEN
                CALL hfx_one_pair(ik, jq, 1.0_dp, fj, pfl, u_empty(:, ii, ik), &
                     u_occ(:, jj, jq), work, pot, hx(:, i_empty + ii - 1, ik), epair, &
                     w_q)
              ELSE
                CALL hfx_one_pair(ik, iq, 1.0_dp, fj, pfl, u_empty(:, ii, ik), &
                     u_occ(:, jj, iq), work, pot, hx(:, i_empty + ii - 1, ik), epair)
              END IF
            END DO
          END DO
        END DO
      END DO
      DEALLOCATE(u_occ, u_empty)
    END DO
    DEALLOCATE(work, pot)
    IF (n_cp_grps > 1) CALL MPI_GlobSumC2(hx, ngkx_l * nstate * nkpt, cp_inter_grp)
  CALL tm_stop(TM_HFX_EMPTY)   ! timing
  END SUBROUTINE hfx_apply_empty

  ! Occupied and empty column ranges of one spin (5.14). Empty bands are
  ! appended: closed shell has one set; open shell has spin 1 then spin 2.
  SUBROUTINE k_hfx_empty_range(ispin, i_occ, n_occ, i_empty)
    USE electronic_state, ONLY: open_shell, n_el_down, n_el_up, nstate
    USE kpoint_types, ONLY: k_nempty
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ispin
    INTEGER, INTENT(OUT) :: i_occ, n_occ, i_empty
    INTEGER :: n_old

    IF (open_shell) THEN
      n_old = n_el_up + n_el_down
      IF (ispin == 1) THEN
        i_occ = 1
        n_occ = n_el_up
        i_empty = n_old + 1
      ELSE
        i_occ = n_el_up + 1
        n_occ = n_el_down
        i_empty = n_old + k_nempty + 1
      END IF
    ELSE
      n_occ = nstate - k_nempty
      i_occ = 1
      i_empty = n_occ + 1
    END IF
  END SUBROUTINE k_hfx_empty_range

  !==========================================================================
  ! hfx_cache_orbitals
  !--------------------------------------------------------------------------
  ! Purpose: real-space orbitals of one spin block, one complex orbital per FFT.
  ! Equation: u = FFT^-1(c). Dense transform, the same call apply_H_k makes.
  ! Arguments:
  !   i1                       intent(in)   first band of the block (1-based)
  !   nblk                     intent(in)   bands in the block
  !   uorb(max_fft,nblk,nkpt)  intent(out)  real-space orbitals
  ! Parallelisation: fft_backward on the current group. c_src, when passed,
  !   is the allgathered orbital set. Otherwise orb_k is read, which on one
  !   group already holds every k.
  ! Spec section: 5.8, D6, K8.
  !==========================================================================
  SUBROUTINE hfx_cache_orbitals(i1, nblk, uorb, c_src)
    USE fft_interface, ONLY: fft_backward
    USE fft_maps, ONLY: max_fft
    USE kpoint_types, ONLY: orb_k, fft_idx_k, ngk_l, nkpt
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: i1, nblk
    COMPLEX(dp), INTENT(OUT) :: uorb(max_fft, nblk, nkpt)
    COMPLEX(dp), OPTIONAL, INTENT(IN) :: c_src(:, :, :)
    COMPLEX(dp), POINTER :: work(:)
    INTEGER :: ii, ik, m

    ALLOCATE(work(max_fft))
    DO ik = 1, nkpt
      DO ii = 1, nblk
        work = (0.0_dp, 0.0_dp)
        DO m = 1, ngk_l(ik)
          IF (PRESENT(c_src)) THEN
            work(fft_idx_k(m, ik)) = c_src(m, i1 + ii - 1, ik)
          ELSE
            work(fft_idx_k(m, ik)) = orb_k(m, i1 + ii - 1, ik)
          END IF
        END DO
        CALL fft_backward(work)
        uorb(:, ii, ik) = work
      END DO
    END DO
    DEALLOCATE(work)
  END SUBROUTINE hfx_cache_orbitals

  !==========================================================================
  ! hfx_pairs_tr
  !--------------------------------------------------------------------------
  ! Purpose: exchange pairs on the full mesh after time-reversal reduction.
  ! Equation (5.8, D3): weight of every full-mesh point is 1/N, N = nk_full,
  !   not the doubled SCF weight. A dropped point has u(r) = conj(u_stored).
  !   ehfx includes both the stored point and its partner. hx is written
  !   only for a stored point, and only from that point's own pairs: the
  !   partner residual is the conjugate, and 5.13 does not multiply the
  !   search direction by w_k.
  ! Arguments:
  !   i1, nblk, pfl          intent(in)     spin block and the shell factor
  !   uorb                   intent(in)     stored-set real-space orbitals
  !   work, pot              intent(inout)  FFT workspace
  !   hx                     intent(inout)  H_x of the stored set
  !   npair_spin             intent(inout)  pair count for the K6_PAIRS line
  ! Parallelisation: the owner of the stored k does that k and its partner.
  !   With one group every rank does every pair. No MPI in this routine.
  ! Spec section: 5.8, D3, K8.
  !==========================================================================
  SUBROUTINE hfx_pairs_tr(i1, nblk, pfl, uorb, work, pot, hx, npair_spin)
    USE electronic_state, ONLY: ehfx, nstate, occ
    USE fft_maps, ONLY: max_fft
    USE kpoint_types, ONLY: ngkx_l, nk_full, nkpt, tr_partner, tr_store, xk_full
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: n_cp_grps
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: i1, nblk
    REAL(dp), INTENT(IN) :: pfl
    COMPLEX(dp), INTENT(IN) :: uorb(max_fft, nblk, nkpt)
    COMPLEX(dp), POINTER, INTENT(INOUT) :: work(:), pot(:)
    COMPLEX(dp), INTENT(INOUT) :: hx(ngkx_l, nstate, nkpt)
    INTEGER, INTENT(INOUT) :: npair_spin
    INTEGER :: ifull, iqfull, ii, jj, ik, iq
    REAL(dp) :: epair, fi, fj, w_one
    REAL(dp) :: qdiff(3)
    LOGICAL :: owned, write_hx
    COMPLEX(dp), ALLOCATABLE :: u_full(:, :, :)

    w_one = 1.0_dp / REAL(nk_full, dp)
    ALLOCATE(u_full(max_fft, nblk, nk_full))
    DO ifull = 1, nk_full
      ik = tr_store(ifull)
      IF (tr_partner(ifull)) THEN
        u_full(:, :, ifull) = CONJG(uorb(:, :, ik))
      ELSE
        u_full(:, :, ifull) = uorb(:, :, ik)
      END IF
    END DO
    DO ifull = 1, nk_full
      ik = tr_store(ifull)
      owned = .TRUE.
      IF (n_cp_grps > 1) owned = k_pool_owns(ik)
      write_hx = .NOT. tr_partner(ifull)
      DO iqfull = 1, nk_full
        iq = tr_store(iqfull)
        qdiff = xk_full(1:3, ifull) - xk_full(1:3, iqfull)
        DO ii = 1, nblk
          fi = occ(i1 + ii - 1)
          IF (fi == 0.0_dp) CYCLE
          DO jj = 1, nblk
            fj = occ(i1 + jj - 1)
            IF (fj == 0.0_dp) CYCLE
            npair_spin = npair_spin + 1
            IF (.NOT. owned) CYCLE
            CALL hfx_one_pair(ik, iq, fi, fj, pfl, u_full(:, ii, ifull), u_full(:, jj, iqfull), &
                 work, pot, hx(:, i1 + ii - 1, ik), epair, w_one, qdiff, &
                 ifull == iqfull, write_hx, wpair=w_one * w_one)
            ehfx = ehfx + w_one * w_one * epair
          END DO
        END DO
      END DO
    END DO
    DEALLOCATE(u_full)
  END SUBROUTINE hfx_pairs_tr

  !==========================================================================
  ! hfx_pairs_qmesh
  !--------------------------------------------------------------------------
  ! Purpose: exchange pairs on a coarser q mesh.
  ! Equation (5.8, Appendix B, K8): w_k = 1/nk_full and w_q = 1/N_q.
  !   The partner of full-mesh point ifull at coarse q is kq_map(ifull, iq).
  !   After time reversal a dropped point has u(r) = conj(u_stored), and hx
  !   is written only for a stored point. The q vector is the full-mesh
  !   difference xk(k)-xk(k-q).
  ! Arguments: the same as hfx_pairs_tr.
  ! Parallelisation: the owner of the stored k does that full-mesh point.
  !   With one group every rank does every pair. No MPI in this routine.
  ! Spec section: 5.8, D3, K8, Appendix B.
  !==========================================================================
  SUBROUTINE hfx_pairs_qmesh(i1, nblk, pfl, uorb, work, pot, hx, npair_spin)
    USE electronic_state, ONLY: ehfx, nstate, occ
    USE fft_maps, ONLY: max_fft
    USE kpoint_types, ONLY: kq_map, ngkx_l, nk_full, nkpt, nq_mesh, tr_partner, &
         tr_store, xk_full
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: n_cp_grps
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: i1, nblk
    REAL(dp), INTENT(IN) :: pfl
    COMPLEX(dp), INTENT(IN) :: uorb(max_fft, nblk, nkpt)
    COMPLEX(dp), POINTER, INTENT(INOUT) :: work(:), pot(:)
    COMPLEX(dp), INTENT(INOUT) :: hx(ngkx_l, nstate, nkpt)
    INTEGER, INTENT(INOUT) :: npair_spin
    INTEGER :: ifull, iq, iqfull, ii, jj, ik, jq
    REAL(dp) :: epair, fi, fj, w_k, w_q
    REAL(dp) :: qdiff(3)
    LOGICAL :: owned, write_hx
    COMPLEX(dp), ALLOCATABLE :: u_full(:, :, :)

    w_k = 1.0_dp / REAL(nk_full, dp)
    w_q = 1.0_dp / REAL(nq_mesh, dp)
    ALLOCATE(u_full(max_fft, nblk, nk_full))
    DO ifull = 1, nk_full
      ik = tr_store(ifull)
      IF (tr_partner(ifull)) THEN
        u_full(:, :, ifull) = CONJG(uorb(:, :, ik))
      ELSE
        u_full(:, :, ifull) = uorb(:, :, ik)
      END IF
    END DO
    DO ifull = 1, nk_full
      ik = tr_store(ifull)
      owned = .TRUE.
      IF (n_cp_grps > 1) owned = k_pool_owns(ik)
      write_hx = .NOT. tr_partner(ifull)
      DO iq = 1, nq_mesh
        iqfull = kq_map(ifull, iq)
        jq = tr_store(iqfull)
        qdiff = xk_full(1:3, ifull) - xk_full(1:3, iqfull)
        DO ii = 1, nblk
          fi = occ(i1 + ii - 1)
          IF (fi == 0.0_dp) CYCLE
          DO jj = 1, nblk
            fj = occ(i1 + jj - 1)
            IF (fj == 0.0_dp) CYCLE
            npair_spin = npair_spin + 1
            IF (.NOT. owned) CYCLE
            CALL hfx_one_pair(ik, jq, fi, fj, pfl, u_full(:, ii, ifull), &
                 u_full(:, jj, iqfull), work, pot, hx(:, i1 + ii - 1, ik), epair, &
                 w_q, qdiff, ifull == iqfull, write_hx, wpair=w_k * w_q)
            ehfx = ehfx + w_k * w_q * epair
          END DO
        END DO
      END DO
    END DO
    DEALLOCATE(u_full)
  END SUBROUTINE hfx_pairs_qmesh

  !==========================================================================
  ! hfx_one_pair
  !--------------------------------------------------------------------------
  ! Purpose: one ordered same-spin pair. Energy of both hemispheres, G = 0
  !   once, and the addition to H_x|psi_i,k>.
  ! Equation (5.8): rho = conj(u_j)*u_i / Omega. vpot = -pfl*f_i*f_j*v*rho.
  !   epair = sum_G Re(vpot*conj(rho)), before the cell_volume factor.
  !   At q = 0 and G = 0 the kernel is v0, or v0_k(ik) on a multi-point LIST.
  !   hx_col += w_q * (2/f_i) * gathered. gathered is the dense FFT of vpot*u_j.
  ! Arguments:
  !   ik, iq              intent(in)     k of i, q of j
  !   fi, fj, pfl         intent(in)     occupations and the shell prefactor
  !   u_i(:), u_j(:)      intent(in)     real-space orbitals
  !   work(:), pot(:)     intent(inout)  FFT workspace
  !   hx_col(:)           intent(inout)  one column of H_x|psi>
  !   epair               intent(out)    pair energy before * cell_volume
  !   wq_in               intent(in), optional  q weight; default wk(iq)
  !   qcart_in(3)         intent(in), optional  k-q; default xk(ik)-xk(iq)
  !   same_in             intent(in), optional  q = 0; default ik == iq
  !   do_hx               intent(in), optional  write hx; default true
  ! Parallelisation: reads the local density G list. No MPI.
  ! Spec section: 5.8, D3, Appendix B.
  !==========================================================================
  SUBROUTINE hfx_one_pair(ik, iq, fi, fj, pfl, u_i, u_j, work, pot, hx_col, epair, &
       wq_in, qcart_in, same_in, do_hx, wpair)
    USE cell_opt_types, ONLY: want_stress
    USE cell_types, ONLY: cell_volume, g0_stat, gvec, hg, NNR1, ngrho_l, twopibya2
    USE constants, ONLY: fourpi
    USE fft_interface, ONLY: fft_backward, fft_forward
    USE fft_maps, ONLY: map_grid1d_m, map_grid1d_p
    USE kpoint_types, ONLY: fft_idx_k, ngk_l, wk, xk
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, iq
    REAL(dp), INTENT(IN) :: fi, fj, pfl
    COMPLEX(dp), INTENT(IN) :: u_i(:), u_j(:)
    COMPLEX(dp), POINTER, INTENT(INOUT) :: work(:), pot(:)
    COMPLEX(dp), INTENT(INOUT) :: hx_col(:)
    REAL(dp), INTENT(OUT) :: epair
    REAL(dp), OPTIONAL, INTENT(IN) :: wq_in
    REAL(dp), OPTIONAL, INTENT(IN) :: qcart_in(3)
    LOGICAL, OPTIONAL, INTENT(IN) :: same_in, do_hx
    REAL(dp), OPTIONAL, INTENT(IN) :: wpair
    INTEGER :: ig, ir, m
    REAL(dp) :: g2, gsq, pf, vk, wq
    REAL(dp) :: qcart(3), gv(3)
    COMPLEX(dp) :: rho, vp
    LOGICAL :: same_k, write_hx

    pf = pfl * fi * fj
    wq = wk(iq)
    IF (PRESENT(wq_in)) wq = wq_in
    same_k = (ik == iq)
    IF (PRESENT(same_in)) same_k = same_in
    write_hx = .TRUE.
    IF (PRESENT(do_hx)) write_hx = do_hx
    IF (.NOT. same_k) THEN
      IF (PRESENT(qcart_in)) THEN
        qcart = qcart_in
      ELSE
        qcart = xk(1:3, ik) - xk(1:3, iq)
      END IF
    END IF
    work = (0.0_dp, 0.0_dp)
    DO ir = 1, NNR1
      work(ir) = CONJG(u_j(ir)) * u_i(ir) / cell_volume
    END DO
    CALL fft_forward(work)

    pot = (0.0_dp, 0.0_dp)
    epair = 0.0_dp
    DO ig = 1, ngrho_l
      IF (same_k) THEN
        IF (g0_stat .AND. ig == 1) THEN
          IF (list_kernel) THEN
            vk = v0_k(ik)
          ELSE
            vk = v0
          END IF
        ELSE
          g2 = twopibya2 * hg(ig)
          vk = fourpi / g2
        END IF
        rho = work(map_grid1d_p(ig))
        vp = -pf * vk * rho
        pot(map_grid1d_p(ig)) = vp
        epair = epair + REAL(vp * CONJG(rho), dp)
        IF (want_stress .AND. PRESENT(wpair)) THEN
          IF (g0_stat .AND. ig == 1) THEN
            CALL hfx_k_add_x0(ik, wpair * (-pf) * REAL(rho * CONJG(rho), dp))
          ELSE
            gv = gvec(1:3, ig)
            CALL hfx_k_add_dv(vk, gv, hg(ig), wpair * (-pf) * REAL(rho * CONJG(rho), dp))
          END IF
        END IF
        IF (.NOT. (g0_stat .AND. ig == 1)) THEN
          rho = work(map_grid1d_m(ig))
          vp = -pf * vk * rho
          pot(map_grid1d_m(ig)) = vp
          epair = epair + REAL(vp * CONJG(rho), dp)
          IF (want_stress .AND. PRESENT(wpair)) THEN
            gv = -gvec(1:3, ig)
            CALL hfx_k_add_dv(vk, gv, hg(ig), wpair * (-pf) * REAL(rho * CONJG(rho), dp))
          END IF
        END IF
      ELSE
        IF (g0_stat .AND. ig == 1) THEN
          gv = qcart
          gsq = DOT_PRODUCT(gv, gv)
          IF (gsq <= 1.0e-18_dp) THEN
            WRITE(6, '(A)') 'e_hfx_k: q+G is zero for k /= q'
            STOP
          END IF
          vk = fourpi / (twopibya2 * gsq)
          rho = work(map_grid1d_p(ig))
          vp = -pf * vk * rho
          pot(map_grid1d_p(ig)) = vp
          epair = epair + REAL(vp * CONJG(rho), dp)
          IF (want_stress .AND. PRESENT(wpair)) THEN
            CALL hfx_k_add_dv(vk, gv, gsq, wpair * (-pf) * REAL(rho * CONJG(rho), dp))
          END IF
        ELSE
          gv = qcart + gvec(1:3, ig)
          gsq = DOT_PRODUCT(gv, gv)
          IF (gsq <= 1.0e-18_dp) THEN
            WRITE(6, '(A)') 'e_hfx_k: q+G is zero for k /= q'
            STOP
          END IF
          vk = fourpi / (twopibya2 * gsq)
          rho = work(map_grid1d_p(ig))
          vp = -pf * vk * rho
          pot(map_grid1d_p(ig)) = vp
          epair = epair + REAL(vp * CONJG(rho), dp)
          IF (want_stress .AND. PRESENT(wpair)) THEN
            CALL hfx_k_add_dv(vk, gv, gsq, wpair * (-pf) * REAL(rho * CONJG(rho), dp))
          END IF
          gv = qcart - gvec(1:3, ig)
          gsq = DOT_PRODUCT(gv, gv)
          IF (gsq <= 1.0e-18_dp) THEN
            WRITE(6, '(A)') 'e_hfx_k: q+G is zero for k /= q'
            STOP
          END IF
          vk = fourpi / (twopibya2 * gsq)
          rho = work(map_grid1d_m(ig))
          vp = -pf * vk * rho
          pot(map_grid1d_m(ig)) = vp
          epair = epair + REAL(vp * CONJG(rho), dp)
          IF (want_stress .AND. PRESENT(wpair)) THEN
            CALL hfx_k_add_dv(vk, gv, gsq, wpair * (-pf) * REAL(rho * CONJG(rho), dp))
          END IF
        END IF
      END IF
    END DO

    IF (write_hx) THEN
      CALL fft_backward(pot)
      DO ir = 1, NNR1
        pot(ir) = pot(ir) * u_j(ir)
      END DO
      CALL fft_forward(pot)
      DO m = 1, ngk_l(ik)
        hx_col(m) = hx_col(m) + wq * (2.0_dp / fi) * pot(fft_idx_k(m, ik))
      END DO
    END IF
  END SUBROUTINE hfx_one_pair

  ! Clear the k-point stress accumulators. Called at the start of e_hfx_k.
  SUBROUTINE hfx_k_stress_zero()
    USE cell_opt_types, ONLY: want_stress
    USE kpoint_types, ONLY: kpt_from_list, nkpt
    IMPLICIT NONE

    hfx_kst = 0.0_dp
    hfx_x0 = 0.0_dp
    IF (.NOT. want_stress) RETURN
    IF (kpt_from_list .AND. nkpt > 1) THEN
      IF (ALLOCATED(hfx_x0_k)) THEN
        IF (SIZE(hfx_x0_k) /= nkpt) DEALLOCATE(hfx_x0_k)
      END IF
      IF (.NOT. ALLOCATED(hfx_x0_k)) ALLOCATE(hfx_x0_k(nkpt))
      hfx_x0_k = 0.0_dp
    END IF
  END SUBROUTINE hfx_k_stress_zero

  ! Weight of v(0), or of v_k(0) on a multi-point list. x0 is the coefficient
  ! of the kernel in the pair energy, before the cell_volume factor.
  SUBROUTINE hfx_k_add_x0(ik, x0)
    USE kpoint_types, ONLY: kpt_from_list, nkpt
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik
    REAL(dp), INTENT(IN) :: x0

    IF (kpt_from_list .AND. nkpt > 1) THEN
      hfx_x0_k(ik) = hfx_x0_k(ik) + x0
    ELSE
      hfx_x0 = hfx_x0 + x0
    END IF
  END SUBROUTINE hfx_k_add_x0

  ! One hemisphere of q+G /= 0. gv is q+G in units of 2*pi/a, gsq = |gv|**2.
  ! dv/d eps(a,b) = v * 2 gv_a gv_b / gsq, because the frozen unit cancels.
  SUBROUTINE hfx_k_add_dv(vk, gv, gsq, xwt)
    IMPLICIT NONE
    REAL(dp), INTENT(IN) :: vk, gv(3), gsq, xwt
    INTEGER :: ia, ib
    REAL(dp) :: dv

    DO ib = 1, 3
      DO ia = 1, 3
        dv = vk * 2.0_dp * gv(ia) * gv(ib) / gsq
        hfx_kst(ia, ib) = hfx_kst(ia, ib) + xwt * dv
      END DO
    END DO
  END SUBROUTINE hfx_k_add_dv

  ! Kernel part of dE_x/d eps from q+G /= 0, and the G=0 weights.
  ! Both are multiplied by Omega. x0_list is filled only for a multi-point list.
  SUBROUTINE hfx_k_stress_take(st_nz, x0, x0_list)
    USE cell_types, ONLY: cell_volume
    USE kpoint_types, ONLY: kpt_from_list, nkpt
    USE mympi, ONLY: MPI_GlobSumR2, MPI_GlobSumR2s
    USE parallel_env, ONLY: cp_inter_grp, n_cp_grps
    IMPLICIT NONE
    REAL(dp), INTENT(OUT) :: st_nz(3, 3), x0
    REAL(dp), INTENT(OUT) :: x0_list(:)
    INTEGER :: ia, ib, ik

    st_nz = hfx_kst
    x0 = hfx_x0
    CALL MPI_GlobSumR2(st_nz, 9)
    CALL MPI_GlobSumR2s(x0)
    IF (n_cp_grps > 1) THEN
      DO ib = 1, 3
        DO ia = 1, 3
          CALL MPI_GlobSumR2s(st_nz(ia, ib), cp_inter_grp)
        END DO
      END DO
      CALL MPI_GlobSumR2s(x0, cp_inter_grp)
    END IF
    st_nz = st_nz * cell_volume
    x0 = x0 * cell_volume
    x0_list = 0.0_dp
    IF (kpt_from_list .AND. nkpt > 1) THEN
      IF (.NOT. ALLOCATED(hfx_x0_k)) THEN
        WRITE(6, '(A)') 'hfx_k_stress_take: list weights were not collected'
        STOP
      END IF
      IF (SIZE(x0_list) < nkpt) THEN
        WRITE(6, '(A)') 'hfx_k_stress_take: x0_list is shorter than nkpt'
        STOP
      END IF
      x0_list(1:nkpt) = hfx_x0_k
      CALL MPI_GlobSumR2(x0_list(1:nkpt), nkpt)
      IF (n_cp_grps > 1) THEN
        DO ik = 1, nkpt
          CALL MPI_GlobSumR2s(x0_list(ik), cp_inter_grp)
        END DO
      END IF
      x0_list(1:nkpt) = x0_list(1:nkpt) * cell_volume
    END IF
  END SUBROUTINE hfx_k_stress_take

END MODULE hfx_k
