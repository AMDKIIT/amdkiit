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

  ! k points: stage 3.
  SUBROUTINE stress_nl_k(st)
    REAL(KIND=dp), INTENT(OUT) :: st(3, 3)
    st = 0.0_dp
  END SUBROUTINE stress_nl_k

END MODULE stress_nonlocal
