! -----------------------------------------------------------------------------
! Phase 1 / Davidson (Spec §6.1): pure fixed-potential H|psi>
!
! Purpose
!   Expose apply_H(nvec, psi_in, hpsi_out) that applies the current Kohn–Sham
!   Hamiltonian (kinetic + local V_POT + non-local PP) with the potential held
!   FIXED. No density rebuild, no occupation factors, no overall minus sign,
!   no Lagrange (FORCES) projection.
!
! Public routines
!   apply_H              — Spec §6.1 kernel
!   scale_hpsi_to_grad   — C2_i = -f_i * H|psi_i> (minimizer wrapper helper)
!
! Spec sections
!   §6.1 Fixed-potential H application; §5.9 Gamma Im c(G=0)=0 after apply_H
!
! Gamma vs k-point
!   Gamma half-sphere only (current code path). The real-space V*psi FFT uses
!   the existing +G/−G packing; the packed FP/FM reconstruction is divided by
!   two so that hpsi carries the physical V|psi>, while kinetic uses
!   0.5*|G|^2 = 0.5*twopibya2*hg (Ha). With that convention the legacy
!   VPSI+FNONLOC gradient equals -f * apply_H(psi) for occupied bands
!   (CODEBASE_MAP §d; packing factor 2 cancels the f/2 in VPSI).
!
! Date: 2026-11-09 (Davidson Phase 1)
! -----------------------------------------------------------------------------
MODULE apply_h_mod
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: apply_H, scale_hpsi_to_grad

  ! Half of the FP/FM packing factor that VPSI's two-state FFT unpack produces.
  REAL(dp), PARAMETER :: inv_pack = 0.5_dp

CONTAINS

  !============================================================================
  ! apply_H
  !----------------------------------------------------------------------------
  ! Purpose: hpsi_out = H|psi_in> with the CURRENT fixed potential (Spec §6.1).
  ! Equation: H = T + V_loc+H+XC + V_NL,   T(G) = 0.5 * |G|^2 (Ha)
  ! Arguments:
  !   nvec     (in)  number of vectors (any; not necessarily orbitals)
  !   psi_in   (in)  input PW coefficients, shape (ngpw_l, nvec), complex(dp)
  !   hpsi_out (out) H|psi>, same shape; Im c(G=0) cleared on the G=0 owner
  ! Parallelization: fnl/upf_fnl perform MPI_GlobSumR2 on projectors; FFTs use
  !   the existing stick distribution. No extra reductions in this routine.
  ! Errors: aborts if nvec < 1 or V_POT is not associated.
  !============================================================================
  SUBROUTINE apply_H(nvec, psi_in, hpsi_out)
    USE cell_types, ONLY: ngpw_l, g0_stat
    USE electronic_state, ONLY: V_POT
    USE ions_types, ONLY: l_upf
    USE pseudopotential, ONLY: fnl, upf_fnl
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec
    COMPLEX(dp), INTENT(IN)  :: psi_in(ngpw_l, nvec)
    COMPLEX(dp), INTENT(OUT) :: hpsi_out(ngpw_l, nvec)
    INTEGER :: ist, ig

  CALL tm_start(TM_APPLY_H)   ! timing
    IF (nvec < 1) THEN
      WRITE(6,*) 'apply_H: nvec < 1'
      STOP
    END IF
    IF (.NOT. ASSOCIATED(V_POT)) THEN
      WRITE(6,*) 'apply_H: V_POT is not associated (potential not built)'
      STOP
    END IF

    hpsi_out = (0.0_dp, 0.0_dp)

    ! Projectors for THESE vectors (overwrites module beta_psi; callers that still
    ! need <beta|orb> must recompute fnl(orb) afterwards — wfn_opt does via
    ! pp_energy before the next energy evaluation, and e_total after apply_H
    ! on orb sees matching projectors when psi_in is orb).
    IF (l_upf) THEN
      CALL upf_fnl(psi_in, nvec)
    ELSE
      CALL fnl(psi_in, nvec)
    END IF

    CALL apply_h_local(nvec, psi_in, hpsi_out)
    CALL apply_h_nl(nvec, hpsi_out)

    ! Spec §5.9: Gamma invariant — Im c(G=0) = 0 after apply_H
    IF (g0_stat) THEN
      DO ist = 1, nvec
        hpsi_out(1, ist) = CMPLX(REAL(hpsi_out(1, ist), dp), 0.0_dp, KIND=dp)
      END DO
    END IF
  CALL tm_stop(TM_APPLY_H)   ! timing
  END SUBROUTINE apply_H

  !============================================================================
  ! apply_h_local (private)
  !----------------------------------------------------------------------------
  ! Purpose: add T|psi> + V_POT|psi> into hpsi_out (accumulate).
  ! Equation: T(G) = 0.5 * twopibya2 * hg(G); V from FFT with packing/2.
  ! Why packing/2: VPSI packs psi(+G) and conj(psi) at -G; after V*psi and the
  !   forward FFT, FP+FM reconstructs 2*(V psi)_G. Dividing by 2 recovers the
  !   physical V|psi> so that -f * apply_H matches the legacy -FI*(|G|^2 + pack)
  !   gradient with FI = f/2.
  !============================================================================
  SUBROUTINE apply_h_local(nvec, psi_in, hpsi_out)
    USE parallel_env, ONLY: icpu
    USE cell_types, ONLY: ngpw_l, Ggridinfo, nrlead, g0_stat, NNR1, twopibya2, hg
    USE fft_maps, ONLY: MAX_FFT, map_grid1d_p_pw, map_grid1d_m_pw
    USE electronic_state, ONLY: open_shell, nspin_den, n_el_up, V_POT
    USE constants
    USE fft_interface, ONLY: fft_forward, fft_backward
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec
    COMPLEX(dp), INTENT(IN)    :: psi_in(ngpw_l, nvec)
    COMPLEX(dp), INTENT(INOUT) :: hpsi_out(ngpw_l, nvec)

    COMPLEX(dp), POINTER :: psy(:)
    COMPLEX(dp) :: fp, fm, vpsi_g
    REAL(dp) :: tkin
    INTEGER :: ia, ig, i, ib, is1, is2, ibb, nsta

  CALL tm_start(TM_APPLY_H_LOCAL)   ! timing
    ALLOCATE(psy(MAX_FFT))

    DO ia = 1, nvec, 2
      psy = (0.0_dp, 0.0_dp)
      nsta = MIN((nvec - ia + 2) / 2, 1)
      DO ib = 1, nsta
        i = ia + 2 * (ib - 1)
        ibb = (ib - 1) * (Ggridinfo(6, icpu)) * nrlead(1)
        is1 = i
        is2 = i + 1
        IF (is2 > nvec) THEN
          DO ig = 1, ngpw_l
            psy(map_grid1d_p_pw(ig) + ibb) = psi_in(ig, is1)
            psy(map_grid1d_m_pw(ig) + ibb) = DCONJG(psi_in(ig, is1))
          END DO
          IF (g0_stat) psy(map_grid1d_p_pw(1) + ibb) = psi_in(1, is1)
        ELSE
          DO ig = 1, ngpw_l
            psy(map_grid1d_p_pw(ig) + ibb) = psi_in(ig, is1) + UIMAG * psi_in(ig, is2)
            psy(map_grid1d_m_pw(ig) + ibb) = DCONJG(psi_in(ig, is1)) + UIMAG * DCONJG(psi_in(ig, is2))
          END DO
          IF (g0_stat) psy(map_grid1d_p_pw(1) + ibb) = psi_in(1, is1) + UIMAG * psi_in(1, is2)
        END IF
      END DO

      CALL fft_backward(psy)

      IF (open_shell .AND. nspin_den == 2) THEN
        IF (ia == n_el_up) THEN
          DO ig = 1, NNR1
            psy(ig) = V_POT(ig, 1) * DREAL(psy(ig)) + UIMAG * V_POT(ig, 2) * DIMAG(psy(ig))
          END DO
        ELSE IF (ia > n_el_up) THEN
          DO ig = 1, NNR1
            psy(ig) = V_POT(ig, 2) * psy(ig)
          END DO
        ELSE
          DO ig = 1, NNR1
            psy(ig) = V_POT(ig, 1) * psy(ig)
          END DO
        END IF
      ELSE
        DO ig = 1, NNR1
          psy(ig) = V_POT(ig, nspin_den) * psy(ig)
        END DO
      END IF

      CALL fft_forward(psy)

      DO ib = 1, nsta
        i = ia + 2 * (ib - 1)
        ! Match VPSI's IBB expression (including the historical (ib-1)^2 factor).
        ibb = (ib - 1) * (ib - 1) * (Ggridinfo(6, icpu)) * nrlead(1)
        is1 = i
        is2 = i + 1
        DO ig = 1, ngpw_l
          fp = psy(map_grid1d_p_pw(ig) + ibb) + psy(map_grid1d_m_pw(ig) + ibb)
          fm = psy(map_grid1d_p_pw(ig) + ibb) - psy(map_grid1d_m_pw(ig) + ibb)
          tkin = 0.5_dp * twopibya2 * hg(ig)
          ! Packing produces 2*(V psi); inv_pack restores physical V|psi>.
          vpsi_g = inv_pack * DCMPLX(DREAL(fp), DIMAG(fm))
          hpsi_out(ig, is1) = hpsi_out(ig, is1) + tkin * psi_in(ig, is1) + vpsi_g
          IF (is2 <= nvec) THEN
            vpsi_g = inv_pack * DCMPLX(DIMAG(fp), -DREAL(fm))
            hpsi_out(ig, is2) = hpsi_out(ig, is2) + tkin * psi_in(ig, is2) + vpsi_g
          END IF
        END DO
      END DO
    END DO

    DEALLOCATE(psy)
  CALL tm_stop(TM_APPLY_H_LOCAL)   ! timing
  END SUBROUTINE apply_h_local

  !============================================================================
  ! apply_h_nl (private)
  !----------------------------------------------------------------------------
  ! Purpose: add V_NL|psi> into hpsi_out. Uses module beta_psi from the preceding
  !   fnl/upf_fnl call inside apply_H. Factor +1 (Hamiltonian, not -f gradient).
  !============================================================================
  SUBROUTINE apply_h_nl(nvec, hpsi_out)
    USE cell_types, ONLY: ngpw_l, ngpw
    USE ions_types, ONLY: na_max, sp_t, ngh, atom_p_sp, beta_psi, eigr_pw, nghtol, wsg, beta_g, &
         l_upf, upf_ngh, upf_nghtol, lfval, lpval, hlsg
    USE constants
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec
    COMPLEX(dp), INTENT(INOUT) :: hpsi_out(ngpw_l, nvec)

  CALL tm_start(TM_APPLY_H_NL)   ! timing
    IF (l_upf) THEN
      CALL apply_h_nl_upf(nvec, hpsi_out)
    ELSE
      CALL apply_h_nl_kb(nvec, hpsi_out)
    END IF
  CALL tm_stop(TM_APPLY_H_NL)   ! timing
  END SUBROUTINE apply_h_nl

  SUBROUTINE apply_h_nl_kb(nvec, hpsi_out)
    USE cell_types, ONLY: ngpw_l, ngpw
    USE ions_types, ONLY: na_max, sp_t, ngh, atom_p_sp, beta_psi, eigr_pw, nghtol, wsg, beta_g
    USE constants
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec
    COMPLEX(dp), INTENT(INOUT) :: hpsi_out(ngpw_l, nvec)
    INTEGER :: is, iv, i, ig, j, isa0
    COMPLEX(dp) :: auxc(ngpw_l, nvec), dorb_l(ngpw_l, nvec), ctm
    REAL(dp) :: ddia(na_max, nvec), t

    auxc = (0.0_dp, 0.0_dp)
    dorb_l = (0.0_dp, 0.0_dp)
    isa0 = 0
    DO is = 1, sp_t
      DO iv = 1, ngh(is)
        ddia = 0.0_dp
        DO i = 1, nvec
          CALL DCOPY(atom_p_sp(is), beta_psi(1, isa0 + 1, iv, i), 1, ddia(1, i), 1)
        END DO
        IF (ngpw_l > 0) THEN
          CALL DGEMM('N', 'N', 2 * ngpw_l, nvec, atom_p_sp(is), 1.0_dp, &
               eigr_pw(1, isa0 + 1), 2 * ngpw_l, ddia, na_max, 0.0_dp, auxc, 2 * ngpw_l)
          DO i = 1, nvec
            ! Hamiltonian sign: +WSG (legacy FNONLOC used T = -f*WSG into dorb)
            ctm = (0.0_dp, -1.0_dp)**nghtol(iv, is)
            t = wsg(is, iv)
            ctm = ctm * t
            DO ig = 1, ngpw_l
              auxc(ig, i) = ctm * auxc(ig, i)
              dorb_l(ig, i) = dorb_l(ig, i) + beta_g(ig, iv, is) * auxc(ig, i)
            END DO
          END DO
        END IF
      END DO
      isa0 = isa0 + atom_p_sp(is)
    END DO

    IF (ngpw_l > 0 .AND. ngpw > 0) THEN
      DO i = 1, nvec
        DO j = 1, ngpw_l
          hpsi_out(j, i) = hpsi_out(j, i) + dorb_l(j, i)
        END DO
      END DO
    END IF
  END SUBROUTINE apply_h_nl_kb

  SUBROUTINE apply_h_nl_upf(nvec, hpsi_out)
    USE cell_types, ONLY: ngpw_l, ngpw
    USE ions_types, ONLY: na_max, sp_t, upf_ngh, upf_nghtol, lfval, lpval, atom_p_sp, beta_psi, hlsg, &
         eigr_pw, beta_g
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec
    COMPLEX(dp), INTENT(INOUT) :: hpsi_out(ngpw_l, nvec)
    INTEGER :: iv, l, ki, li, jv, l2, lj, kj, ig, isa0, is, i, j, isa, ia
    REAL(dp) :: ddia(na_max, nvec), t, t1, ti, tr
    COMPLEX(dp) :: auxc(ngpw_l, nvec), ctm, c2_local(ngpw_l, nvec)

    c2_local = (0.0_dp, 0.0_dp)
    isa0 = 0
    DO is = 1, sp_t
      DO iv = 1, upf_ngh(is)
        ddia = 0.0_dp
        l = upf_nghtol(iv, is) + 1
        ki = lfval(iv, is)
        li = lpval(iv, is)
        DO jv = 1, upf_ngh(is)
          l2 = upf_nghtol(jv, is) + 1
          lj = lpval(jv, is)
          IF (l == l2 .AND. li == lj) THEN
            kj = lfval(jv, is)
            DO i = 1, nvec
              DO ia = 1, atom_p_sp(is)
                isa = isa0 + ia
                ddia(ia, i) = ddia(ia, i) + beta_psi(1, isa, jv, i) * hlsg(ki, kj, l, is)
              END DO
            END DO
          END IF
        END DO
        IF (ngpw_l > 0) THEN
          CALL DGEMM('N', 'N', 2 * ngpw_l, nvec, atom_p_sp(is), 1.0_dp, &
               eigr_pw(1, isa0 + 1), 2 * ngpw_l, ddia, na_max, 0.0_dp, auxc, 2 * ngpw_l)
          DO i = 1, nvec
            ctm = (0.0_dp, -1.0_dp)**upf_nghtol(iv, is)
            ! Hamiltonian sign +1 (legacy UPF_FNONLOC used T = -f)
            t = 1.0_dp
            ctm = ctm * t
            IF (ABS(REAL(ctm)) > 0.01_dp) THEN
              DO ig = 1, ngpw_l
                t1 = beta_g(ig, iv, is) * REAL(ctm)
                tr = REAL(auxc(ig, i))
                ti = AIMAG(auxc(ig, i))
                c2_local(ig, i) = c2_local(ig, i) + CMPLX(t1 * tr, t1 * ti, KIND=dp)
              END DO
            ELSE
              DO ig = 1, ngpw_l
                t1 = beta_g(ig, iv, is) * AIMAG(ctm)
                tr = REAL(auxc(ig, i))
                ti = AIMAG(auxc(ig, i))
                c2_local(ig, i) = c2_local(ig, i) + CMPLX(-t1 * ti, t1 * tr, KIND=dp)
              END DO
            END IF
          END DO
        END IF
      END DO
      isa0 = isa0 + atom_p_sp(is)
    END DO

    IF (ngpw_l > 0 .AND. ngpw > 0) THEN
      DO i = 1, nvec
        DO j = 1, ngpw_l
          hpsi_out(j, i) = hpsi_out(j, i) + c2_local(j, i)
        END DO
      END DO
    END IF
  END SUBROUTINE apply_h_nl_upf

  !============================================================================
  ! scale_hpsi_to_grad
  !----------------------------------------------------------------------------
  ! Purpose: convert H|psi> into the legacy electronic gradient used by PCG:
  !   grad_i = -f_i * H|psi_i>, with f_i = 1 when occupation is ~0 (legacy).
  ! Does NOT apply FORCES (Lagrange projection stays on the minimizer path).
  !============================================================================
  SUBROUTINE scale_hpsi_to_grad(nvec, occ, hpsi)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec
    REAL(dp), INTENT(IN) :: occ(nvec)
    COMPLEX(dp), INTENT(INOUT) :: hpsi(:, :)
    INTEGER :: i
    REAL(dp) :: fi

    DO i = 1, nvec
      fi = occ(i)
      IF (fi < 1.0e-5_dp) fi = 1.0_dp
      hpsi(:, i) = -fi * hpsi(:, i)
    END DO
  END SUBROUTINE scale_hpsi_to_grad

END MODULE apply_h_mod
