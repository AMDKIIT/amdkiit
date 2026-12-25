! -----------------------------------------------------------------------------
! Stress of the nonlocal pseudopotential, Gamma and k points.
!
! Equation, with q = k+G, p_i = <beta_i|psi> and D = wsg (KB) or hlsg (UPF):
!   E_nl = sum_k w_k sum_n f_n sum_ij D_ij conj(p_i) p_j
!   dE_nl/d eps(a,b) = - delta_ab E_nl
!       + 2 sum_k w_k sum_n f_n sum_ij D_ij Re[ conj(p_i) dp_j(a,b) ]
!   dp_j uses  dbeta/d eps(a,b) = - q_b d/dq_a [ F(|q|) Y_lm(q) ].
!   dF/dq is the derivative of the spline of nlpro / build_twnl_k. The gradient of
!   Y_lm is a central difference of compute_yL.
!
! Cost: six more projections, about six times the nonlocal energy, once per
!   geometry.
!
! Called from: stress_total (stress).
! Plan: doc/plans/CELL_OPT_PLAN.md, section 5.
! -----------------------------------------------------------------------------
MODULE stress_nonlocal
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: stress_nl_gamma, stress_nl_k

CONTAINS

  ! Gamma: real projections, counterpart of pp_energy.
  ! The volume factor 1/sqrt(Omega) in beta gives -delta_ab E_nl.
  ! The G dependence is projected from dbeta/d eps.
  SUBROUTINE stress_nl_gamma(st)
    USE cell_types, ONLY: cell_volume, gamma_point, g0_stat, gvec, hg, ngpw_l, Gcutoff
    USE cell_opt_types, ONLY: radial_g_margin
    USE electronic_state, ONLY: enl, nstate, occ, orb
    USE ions_types, ONLY: atom_p_sp, atom_t, eigr, hlsg, l_upf, lfval, lpval, na_max, &
         ngh, nghcom, nghmax, nghtol, sp_t, tkb, upf_ngh, upf_nghmax, upf_nghtol, wns, wsg
    USE max_parameter_pp, ONLY: nspln
    USE mympi, ONLY: MPI_GlobSumR2
    REAL(KIND=dp), INTENT(OUT) :: st(3, 3)
    INTEGER :: ia, ib, is, iv, jv, n, isa, iat, isa0, ig, il, lp, l, l2, ki, kj, nch, ic
    INTEGER :: ngh_use
    REAL(KIND=dp) :: vol, xx, gtab, dsum_ab, p_i, p_j, dp_i, dp_j, dsum, weight
    REAL(KIND=dp), ALLOCATABLE :: gg(:), fval(:), dfhg(:), ylm(:), dfy(:, :), dbeta(:, :, :)
    REAL(KIND=dp), ALLOCATABLE :: proj(:, :, :), hclip(:)
    REAL(KIND=dp) :: gnow(3), gplus(3), gminus(3), hplus, hminus, yp, ym, dy, delta
    LOGICAL :: active

    st = 0.0_dp
    IF (.NOT. gamma_point) RETURN
    IF (.NOT. ASSOCIATED(orb)) RETURN

    IF (l_upf) THEN
      ngh_use = upf_nghmax
    ELSE
      ngh_use = nghmax
    END IF
    IF (ngh_use < 1) RETURN

    ALLOCATE(gg(nspln), fval(ngpw_l), dfhg(ngpw_l), ylm(ngpw_l), dfy(3, ngpw_l))
    ALLOCATE(dbeta(ngpw_l, ngh_use, sp_t), proj(atom_t, ngh_use, nstate), hclip(ngpw_l))
    gtab = Gcutoff%pw * radial_g_margin
    DO il = 1, nspln
      gg(il) = REAL(il - 1, dp) * gtab / REAL(nspln - 1, dp)
    END DO
    DO ig = 1, ngpw_l
      hclip(ig) = hg(ig)
      IF (hclip(ig) > gg(nspln) + 1.0e-8_dp) hclip(ig) = gg(nspln)
    END DO
    vol = 1.0_dp / SQRT(cell_volume)
    delta = 1.0e-6_dp

    DO ib = 1, 3
      DO ia = 1, 3
        dbeta = 0.0_dp
        DO is = 1, sp_t
          IF (l_upf) THEN
            nch = upf_ngh(is)
          ELSE
            IF (.NOT. tkb(is)) CYCLE
            nch = ngh(is)
          END IF
          DO iv = 1, nch
            IF (l_upf) THEN
              lp = lpval(iv, is)
            ELSE
              lp = nghcom(iv, is)
            END IF
            xx = 0.0_dp
            DO il = 1, nspln
              xx = xx + ABS(wns(il, iv, is))
            END DO
            active = xx > 1.0e-12_dp
            IF (.NOT. active) CYCLE
            CALL spline_inter_d(nspln, gg, wns(1, iv, is), hclip, fval, dfhg, ngpw_l)
            DO ig = 1, ngpw_l
              IF (hg(ig) > gg(nspln) + 1.0e-8_dp .OR. hg(ig) < 1.0e-6_dp) THEN
                dbeta(ig, iv, is) = 0.0_dp
                CYCLE
              END IF
              gnow = gvec(1:3, ig)
              CALL ylm_one(lp, gnow, hg(ig), ylm(ig))
              DO ic = 1, 3
                gplus = gvec(1:3, ig)
                gminus = gvec(1:3, ig)
                gplus(ic) = gplus(ic) + delta
                gminus(ic) = gminus(ic) - delta
                hplus = DOT_PRODUCT(gplus, gplus)
                hminus = DOT_PRODUCT(gminus, gminus)
                CALL ylm_one(lp, gplus, hplus, yp)
                CALL ylm_one(lp, gminus, hminus, ym)
                dy = (yp - ym) / (2.0_dp * delta)
                ! d(F Y)/d g_ic = (dF/dhg)*2*g_ic*Y + F*dY/dg_ic
                dfy(ic, ig) = dfhg(ig) * 2.0_dp * gvec(ic, ig) * ylm(ig) + fval(ig) * dy
              END DO
              ! Plan: dbeta/d eps(a,b) = -q_b d/dq_a [F Y], times 1/sqrt(Omega).
              dbeta(ig, iv, is) = -gvec(ib, ig) * dfy(ia, ig) * vol
            END DO
          END DO
        END DO

        CALL project_real(dbeta, ngh_use, proj)

        dsum_ab = 0.0_dp
        isa0 = 0
        IF (.NOT. l_upf) THEN
          DO is = 1, sp_t
            DO iv = 1, ngh(is)
              DO n = 1, nstate
                DO iat = 1, atom_p_sp(is)
                  isa = isa0 + iat
                  p_i = beta_at(isa, iv, n)
                  dp_i = proj(isa, iv, n)
                  dsum_ab = dsum_ab + wsg(is, iv) * occ(n) * 2.0_dp * p_i * dp_i
                END DO
              END DO
            END DO
            isa0 = isa0 + atom_p_sp(is)
          END DO
        ELSE
          DO is = 1, sp_t
            DO iv = 1, upf_ngh(is)
              l = upf_nghtol(iv, is) + 1
              ki = lfval(iv, is)
              lp = lpval(iv, is)
              DO jv = iv, upf_ngh(is)
                l2 = upf_nghtol(jv, is) + 1
                IF (l2 == l .AND. lpval(jv, is) == lp) THEN
                  kj = lfval(jv, is)
                  dsum = 0.0_dp
                  DO n = 1, nstate
                    IF (occ(n) == 0.0_dp) CYCLE
                    DO iat = 1, atom_p_sp(is)
                      isa = isa0 + iat
                      p_i = beta_at(isa, iv, n)
                      p_j = beta_at(isa, jv, n)
                      dp_i = proj(isa, iv, n)
                      dp_j = proj(isa, jv, n)
                      dsum = dsum + occ(n) * (dp_i * p_j + p_i * dp_j)
                    END DO
                  END DO
                  weight = 1.0_dp
                  IF (iv /= jv) weight = 2.0_dp
                  dsum_ab = dsum_ab + weight * dsum * hlsg(ki, kj, l, is)
                END IF
              END DO
            END DO
            isa0 = isa0 + atom_p_sp(is)
          END DO
        END IF
        st(ia, ib) = dsum_ab
      END DO
    END DO

    DO ia = 1, 3
      st(ia, ia) = st(ia, ia) - enl
    END DO
    DEALLOCATE(gg, fval, dfhg, ylm, dfy, dbeta, proj, hclip)
  END SUBROUTINE stress_nl_gamma

  REAL(KIND=dp) FUNCTION beta_at(isa, iv, n)
    USE ions_types, ONLY: beta_psi
    INTEGER, INTENT(IN) :: isa, iv, n
    beta_at = beta_psi(1, isa, iv, n)
  END FUNCTION beta_at

  SUBROUTINE ylm_one(lp, g, h, y)
    INTEGER, INTENT(IN) :: lp
    REAL(KIND=dp), INTENT(IN) :: g(3), h
    REAL(KIND=dp), INTENT(OUT) :: y
    REAL(KIND=dp) :: hh, gg(3, 1), yy(1)
    hh = h
    gg(:, 1) = g
    CALL compute_yL(lp, 1, hh, gg, yy)
    y = yy(1)
  END SUBROUTINE ylm_one

  ! Same contraction as fnl / upf_fnl, for an arbitrary real projector.
  SUBROUTINE project_real(beta, nch, proj)
    USE cell_types, ONLY: g0_stat, ngpw_l
    USE electronic_state, ONLY: nstate, orb
    USE ions_types, ONLY: atom_p_sp, atom_t, eigr, l_upf, na_max, sp_t, upf_nghtol, nghtol
    USE mympi, ONLY: MPI_GlobSumR2
    INTEGER, INTENT(IN) :: nch
    REAL(KIND=dp), INTENT(IN) :: beta(ngpw_l, nch, sp_t)
    REAL(KIND=dp), INTENT(OUT) :: proj(atom_t, nch, nstate)
    INTEGER :: is, iv, ia, ig, isa, isa0, n, lq
    REAL(KIND=dp) :: er, ei, t, phase
    COMPLEX(KIND=dp) :: ci, scr(ngpw_l, na_max)

    proj = 0.0_dp
    isa0 = 0
    DO is = 1, sp_t
      DO iv = 1, nch_of(is)
        IF (l_upf) THEN
          lq = upf_nghtol(iv, is)
        ELSE
          lq = nghtol(iv, is)
        END IF
        ci = (0.0_dp, -1.0_dp)**lq
        phase = REAL(ci, dp)
        DO ia = 1, atom_p_sp(is)
          isa = isa0 + ia
          DO ig = 1, ngpw_l
            er = REAL(eigr(ig, isa), dp)
            ei = AIMAG(eigr(ig, isa))
            IF (ABS(phase) > 0.5_dp) THEN
              t = beta(ig, iv, is) * phase
              scr(ig, ia) = CMPLX(t * er, t * ei, dp)
            ELSE
              t = beta(ig, iv, is) * AIMAG(ci)
              scr(ig, ia) = CMPLX(-t * ei, t * er, dp)
            END IF
          END DO
        END DO
        IF (g0_stat) THEN
          DO ia = 1, atom_p_sp(is)
            scr(1, ia) = 0.5_dp * scr(1, ia)
          END DO
        END IF
        IF (atom_p_sp(is) > 1) THEN
          CALL dgemm('T', 'N', atom_p_sp(is), nstate, 2 * ngpw_l, 2.0_dp, scr(1, 1), &
               2 * ngpw_l, orb(1, 1), 2 * ngpw_l, 0.0_dp, proj(isa0 + 1, iv, 1), atom_t * nch)
        ELSE
          CALL dgemv('T', 2 * ngpw_l, nstate, 2.0_dp, orb(1, 1), 2 * ngpw_l, scr(1, 1), &
               1, 0.0_dp, proj(isa0 + 1, iv, 1), atom_t * nch)
        END IF
      END DO
      isa0 = isa0 + atom_p_sp(is)
    END DO
    CALL MPI_GlobSumR2(proj, atom_t * nch * nstate)
  END SUBROUTINE project_real

  INTEGER FUNCTION nch_of(is)
    USE ions_types, ONLY: l_upf, ngh, upf_ngh
    INTEGER, INTENT(IN) :: is
    IF (l_upf) THEN
      nch_of = upf_ngh(is)
    ELSE
      nch_of = ngh(is)
    END IF
  END FUNCTION nch_of

  ! k points: complex projections, counterpart of pp_energy_k.
  ! q = k+G. Both halves are stored, so there is no factor 2.
  SUBROUTINE stress_nl_k(st)
    USE cell_types, ONLY: cell_volume, gamma_point, gvec, ngpw_l, Gcutoff
    USE cell_opt_types, ONLY: radial_g_margin
    USE electronic_state, ONLY: enl, nstate, occ
    USE ions_types, ONLY: atom_p_sp, atom_t, eigr_pw, hlsg, l_upf, lfval, lpval, &
         ngh, nghcom, nghmax, nghtol, sp_t, upf_ngh, upf_nghmax, upf_nghtol, wns, wsg
    USE kpoint_types, ONLY: igk, ngk_l, ngkx_l, nkpt, orb_k, wk, xk
    USE kpoints, ONLY: k_pool_owns
    USE max_parameter_pp, ONLY: nspln
    USE mympi, ONLY: MPI_GlobSumC2, MPI_GlobSumR2s
    USE parallel_env, ONLY: cp_inter_grp, n_cp_grps
    REAL(KIND=dp), INTENT(OUT) :: st(3, 3)
    INTEGER :: ia, ib, is, iv, jv, n, isa, iat, isa0, ik, m, il, lp, l, l2, ki, kj, nch
    INTEGER :: nproj, nloc, slot, ic, lang
    REAL(KIND=dp) :: vol, gtab, dsum_ab, dsum, weight, delta, xx
    REAL(KIND=dp) :: q(3), gv(3), qplus(3), qminus(3), h, hp, hm, yp, ym, dy
    REAL(KIND=dp) :: fval, dfhg, y0, dfy(3)
    REAL(KIND=dp) :: h1(1), f1(1), df1(1)
    REAL(KIND=dp), ALLOCATABLE :: gg(:)
    COMPLEX(KIND=dp) :: p_i, p_j, dp_i, dp_j, phase, sf, beta
    COMPLEX(KIND=dp), ALLOCATABLE :: proj(:, :, :), dproj(:, :, :), bcol(:, :), dbcol(:, :), block(:, :)

    st = 0.0_dp
    IF (gamma_point) RETURN
    IF (l_upf) THEN
      nproj = upf_nghmax
    ELSE
      nproj = nghmax
    END IF
    IF (nproj < 1) RETURN

    ALLOCATE(gg(nspln), proj(atom_t, nproj, nstate), dproj(atom_t, nproj, nstate))
    ALLOCATE(bcol(ngkx_l, MAXVAL(atom_p_sp(1:sp_t))), dbcol(ngkx_l, MAXVAL(atom_p_sp(1:sp_t))))
    ALLOCATE(block(MAXVAL(atom_p_sp(1:sp_t)), nstate))
    DO il = 1, nspln
      gg(il) = REAL(il - 1, dp) * (Gcutoff%pw * radial_g_margin) / REAL(nspln - 1, dp)
    END DO
    vol = 1.0_dp / SQRT(cell_volume)
    delta = 1.0e-6_dp

    DO ik = 1, nkpt
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) CYCLE
      END IF
      nloc = ngk_l(ik)
      IF (nloc < 1) CYCLE
      CALL project_k(ik, nloc, nproj, proj)
      DO ib = 1, 3
        DO ia = 1, 3
          dproj = (0.0_dp, 0.0_dp)
          isa0 = 0
          DO is = 1, sp_t
            nch = nch_of(is)
            DO iv = 1, nch
              IF (l_upf) THEN
                lp = lpval(iv, is)
                lang = upf_nghtol(iv, is)
              ELSE
                lp = nghcom(iv, is)
                lang = nghtol(iv, is)
              END IF
              xx = 0.0_dp
              DO il = 1, nspln
                xx = xx + ABS(wns(il, iv, is))
              END DO
              phase = (0.0_dp, -1.0_dp)**lang
              dbcol = (0.0_dp, 0.0_dp)
              IF (xx > 1.0e-12_dp) THEN
                DO m = 1, nloc
                  slot = igk(m, ik)
                  IF (slot <= ngpw_l) THEN
                    gv = gvec(:, slot)
                    sf = eigr_pw(slot, 1)
                  ELSE
                    gv = -gvec(:, slot - ngpw_l)
                  END IF
                  q = xk(:, ik) + gv
                  h = DOT_PRODUCT(q, q)
                  IF (h < 1.0e-6_dp .OR. h > gg(nspln) + 1.0e-8_dp) CYCLE
                  h1(1) = h
                  CALL spline_inter_d(nspln, gg, wns(1, iv, is), h1, f1, df1, 1)
                  fval = f1(1)
                  dfhg = df1(1)
                  CALL ylm_one(lp, q, h, y0)
                  DO ic = 1, 3
                    qplus = q
                    qminus = q
                    qplus(ic) = qplus(ic) + delta
                    qminus(ic) = qminus(ic) - delta
                    hp = DOT_PRODUCT(qplus, qplus)
                    hm = DOT_PRODUCT(qminus, qminus)
                    CALL ylm_one(lp, qplus, hp, yp)
                    CALL ylm_one(lp, qminus, hm, ym)
                    dy = (yp - ym) / (2.0_dp * delta)
                    dfy(ic) = dfhg * 2.0_dp * q(ic) * y0 + fval * dy
                  END DO
                  DO iat = 1, atom_p_sp(is)
                    isa = isa0 + iat
                    IF (slot <= ngpw_l) THEN
                      sf = eigr_pw(slot, isa)
                    ELSE
                      sf = CONJG(eigr_pw(slot - ngpw_l, isa))
                    END IF
                    beta = phase * (-q(ib) * dfy(ia) * vol) * sf
                    dbcol(m, iat) = beta
                  END DO
                END DO
              END IF
              IF (atom_p_sp(is) > 0) THEN
                CALL ZGEMM('C', 'N', atom_p_sp(is), nstate, nloc, (1.0_dp, 0.0_dp), &
                     dbcol, ngkx_l, orb_k(1, 1, ik), ngkx_l, (0.0_dp, 0.0_dp), block, SIZE(block, 1))
                dproj(isa0 + 1:isa0 + atom_p_sp(is), iv, 1:nstate) = block(1:atom_p_sp(is), 1:nstate)
              END IF
            END DO
            isa0 = isa0 + atom_p_sp(is)
          END DO
          CALL MPI_GlobSumC2(dproj, SIZE(dproj))

          dsum_ab = 0.0_dp
          isa0 = 0
          DO is = 1, sp_t
            IF (.NOT. l_upf) THEN
              DO iv = 1, ngh(is)
                DO n = 1, nstate
                  DO iat = 1, atom_p_sp(is)
                    isa = isa0 + iat
                    p_i = proj(isa, iv, n)
                    dp_i = dproj(isa, iv, n)
                    dsum_ab = dsum_ab + wsg(is, iv) * occ(n) * 2.0_dp * REAL(CONJG(p_i) * dp_i, dp)
                  END DO
                END DO
              END DO
            ELSE
              DO iv = 1, upf_ngh(is)
                l = upf_nghtol(iv, is) + 1
                ki = lfval(iv, is)
                lp = lpval(iv, is)
                DO jv = iv, upf_ngh(is)
                  l2 = upf_nghtol(jv, is) + 1
                  IF (l2 == l .AND. lpval(jv, is) == lp) THEN
                    kj = lfval(jv, is)
                    dsum = 0.0_dp
                    DO n = 1, nstate
                      IF (occ(n) == 0.0_dp) CYCLE
                      DO iat = 1, atom_p_sp(is)
                        isa = isa0 + iat
                        p_i = proj(isa, iv, n)
                        p_j = proj(isa, jv, n)
                        dp_i = dproj(isa, iv, n)
                        dp_j = dproj(isa, jv, n)
                        dsum = dsum + occ(n) * REAL(CONJG(dp_i) * p_j + CONJG(p_i) * dp_j, dp)
                      END DO
                    END DO
                    weight = 1.0_dp
                    IF (iv /= jv) weight = 2.0_dp
                    dsum_ab = dsum_ab + weight * dsum * hlsg(ki, kj, l, is)
                  END IF
                END DO
              END DO
            END IF
            isa0 = isa0 + atom_p_sp(is)
          END DO
          st(ia, ib) = st(ia, ib) + wk(ik) * dsum_ab
        END DO
      END DO
    END DO

    CALL sum_k_stress(st)
    DO ia = 1, 3
      st(ia, ia) = st(ia, ia) - enl
    END DO
    DEALLOCATE(gg, proj, dproj, bcol, dbcol, block)
  END SUBROUTINE stress_nl_k

  SUBROUTINE project_k(ik, nloc, nproj, proj)
    USE electronic_state, ONLY: nstate
    USE ions_types, ONLY: atom_p_sp, atom_t, sp_t
    USE kpoint_types, ONLY: ngkx_l, orb_k
    USE mympi, ONLY: MPI_GlobSumC2
    USE pseudopotential_k, ONLY: k_beta_species
    INTEGER, INTENT(IN) :: ik, nloc, nproj
    COMPLEX(KIND=dp), INTENT(OUT) :: proj(atom_t, nproj, nstate)
    INTEGER :: is, iv, isa0, nat
    COMPLEX(KIND=dp), ALLOCATABLE :: beta(:, :), block(:, :)

    proj = (0.0_dp, 0.0_dp)
    isa0 = 0
    DO is = 1, sp_t
      nat = atom_p_sp(is)
      IF (nat > 0 .AND. nch_of(is) > 0) THEN
        ALLOCATE(beta(ngkx_l, nat), block(nat, nstate))
        DO iv = 1, nch_of(is)
          CALL k_beta_species(ik, is, iv, beta)
          CALL ZGEMM('C', 'N', nat, nstate, nloc, (1.0_dp, 0.0_dp), &
               beta, ngkx_l, orb_k(1, 1, ik), ngkx_l, (0.0_dp, 0.0_dp), block, nat)
          proj(isa0 + 1:isa0 + nat, iv, 1:nstate) = block
        END DO
        DEALLOCATE(beta, block)
      END IF
      isa0 = isa0 + nat
    END DO
    CALL MPI_GlobSumC2(proj, SIZE(proj))
  END SUBROUTINE project_k

  SUBROUTINE sum_k_stress(st)
    USE mympi, ONLY: MPI_GlobSumR2s
    USE parallel_env, ONLY: cp_inter_grp, n_cp_grps
    REAL(KIND=dp), INTENT(INOUT) :: st(3, 3)
    INTEGER :: ia, ib
    ! project_k and the derivative projection are already summed over the
    ! CP group, so every rank of the group holds the same tensor. Summing
    ! that tensor again would multiply the stress by the group size.
    ! Pools own different k points, and those contributions still add.
    IF (n_cp_grps > 1) THEN
      DO ib = 1, 3
        DO ia = 1, 3
          CALL MPI_GlobSumR2s(st(ia, ib), cp_inter_grp)
        END DO
      END DO
    END IF
  END SUBROUTINE sum_k_stress

END MODULE stress_nonlocal
