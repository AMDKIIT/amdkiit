! -----------------------------------------------------------------------------
! K2 fixed-potential H|psi> on the compact basis.
!
! Purpose
!   hpsi = (T + V_s + V_NL)|psi> with V_POT held fixed. One complex orbital
!   per FFT. No occupation factor, no inv_pack, no clean_g0_imag, no factor 2.
!
! Public routines
!   apply_H_k        — operator at a chosen k and spin
!   apply_H_k_iface  — davidson apply_h_iface, using k_apply_ik / k_apply_ispin
!
! Spec sections: 5.2, 5.3, 5.4.
! -----------------------------------------------------------------------------
MODULE apply_h_k_mod
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: apply_H_k, apply_H_k_iface
  PUBLIC :: k_apply_ik, k_apply_ispin

  INTEGER :: k_apply_ik = 1
  INTEGER :: k_apply_ispin = 1

CONTAINS

  !==========================================================================
  ! apply_H_k
  !--------------------------------------------------------------------------
  ! Purpose: apply the fixed-potential Hamiltonian at one k point.
  ! Equation: T(m) = 0.5*twopibya2*hgk(m)                         (5.2)
  !   scatter c to fft_idx_k, backward FFT, times V_POT(:,ispin),
  !   forward FFT, gather active rows                            (5.3)
  !   H_NL c = beta * D * p, p = <beta|c>, D = wsg or hlsg       (5.4)
  ! Arguments:
  !   ik, ispin, nvec          intent(in)
  !   psi_in(ngkx_l, nvec)     intent(in)   rows 1:ngk_l(ik) used
  !   hpsi_out(ngkx_l, nvec)   intent(out)  padding rows are 0
  ! Parallelisation: FFTs use the existing stick distribution. Projections
  !   are summed inside k_project. No extra reduction here.
  ! Spec section: 5.2, 5.3, 5.4.
  !==========================================================================
  SUBROUTINE apply_H_k(ik, ispin, nvec, psi_in, hpsi_out)
    USE kpoint_types, ONLY: fft_idx_k, hgk, ngk_l, ngkx_l
    USE cell_types, ONLY: NNR1, twopibya2
    USE electronic_state, ONLY: nspin_den, V_POT
    USE fft_maps, ONLY: max_fft
    USE fft_interface, ONLY: fft_backward, fft_forward
    USE ions_types, ONLY: l_upf
    USE pseudopotential_k, ONLY: k_project
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, ispin, nvec
    COMPLEX(dp), INTENT(IN) :: psi_in(ngkx_l, nvec)
    COMPLEX(dp), INTENT(OUT) :: hpsi_out(ngkx_l, nvec)
    COMPLEX(dp), POINTER :: work(:)
    COMPLEX(dp), ALLOCATABLE :: proj(:, :, :)
    INTEGER :: ivec, m, nloc, ir
    REAL(dp) :: tkin

  CALL tm_start(TM_APPLY_H_K)   ! timing
    IF (nvec < 1) THEN
      WRITE(6, '(A)') 'apply_H_k: nvec < 1'
      STOP
    END IF
    IF (.NOT. ASSOCIATED(V_POT)) THEN
      WRITE(6, '(A)') 'apply_H_k: V_POT is not associated'
      STOP
    END IF
    IF (ispin < 1 .OR. ispin > nspin_den) THEN
      WRITE(6, '(A)') 'apply_H_k: ispin is outside V_POT'
      STOP
    END IF

    nloc = ngk_l(ik)
    hpsi_out = (0.0_dp, 0.0_dp)
    ALLOCATE(work(max_fft))
    DO ivec = 1, nvec
      work = (0.0_dp, 0.0_dp)
      DO m = 1, nloc
        work(fft_idx_k(m, ik)) = psi_in(m, ivec)
      END DO
      CALL fft_backward(work)
      DO ir = 1, NNR1
        work(ir) = V_POT(ir, ispin) * work(ir)
      END DO
      CALL fft_forward(work)
      DO m = 1, nloc
        tkin = 0.5_dp * twopibya2 * hgk(m, ik)
        hpsi_out(m, ivec) = work(fft_idx_k(m, ik)) + tkin * psi_in(m, ivec)
      END DO
    END DO
    DEALLOCATE(work)

    ALLOCATE(proj(SIZE_ATOM(), SIZE_NPROJ(), nvec))
    CALL k_project(ik, nvec, psi_in, proj)
    IF (l_upf) THEN
      CALL add_nl_upf(ik, nvec, proj, hpsi_out)
    ELSE
      CALL add_nl_kb(ik, nvec, proj, hpsi_out)
    END IF
    DEALLOCATE(proj)
  CALL tm_stop(TM_APPLY_H_K)   ! timing
  END SUBROUTINE apply_H_k

  !==========================================================================
  ! apply_H_k_iface
  !--------------------------------------------------------------------------
  ! Purpose: davidson callback. The k point and spin are k_apply_ik and
  !   k_apply_ispin, set by the caller before davidson_solve_k.
  ! Equation: same as apply_H_k.
  ! Arguments: nvec, psi_in(:,:), hpsi_out(:,:) as apply_h_iface.
  ! Parallelisation: that of apply_H_k.
  ! Spec section: 5.2, 5.3, 5.4. K2-d.
  !==========================================================================
  SUBROUTINE apply_H_k_iface(nvec, psi_in, hpsi_out)
    INTEGER, INTENT(IN) :: nvec
    COMPLEX(dp), INTENT(IN) :: psi_in(:, :)
    COMPLEX(dp), INTENT(OUT) :: hpsi_out(:, :)
    CALL apply_H_k(k_apply_ik, k_apply_ispin, nvec, psi_in, hpsi_out)
  END SUBROUTINE apply_H_k_iface

  SUBROUTINE add_nl_kb(ik, nvec, proj, hpsi)
    USE kpoint_types, ONLY: ngk_l, ngkx_l
    USE ions_types, ONLY: atom_p_sp, ngh, sp_t, wsg
    USE pseudopotential_k, ONLY: k_beta_species
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, nvec
    COMPLEX(dp), INTENT(IN) :: proj(:, :, :)
    COMPLEX(dp), INTENT(INOUT) :: hpsi(ngkx_l, nvec)
    INTEGER :: is, iv, ia, isa, isa0, nloc, nat
    COMPLEX(dp), ALLOCATABLE :: beta(:, :), coeff(:, :)

    nloc = ngk_l(ik)
    IF (nloc < 1 .OR. nvec < 1) RETURN
    isa0 = 0
    DO is = 1, sp_t
      nat = atom_p_sp(is)
      IF (nat > 0) THEN
        ALLOCATE(beta(ngkx_l, nat), coeff(nat, nvec))
        DO iv = 1, ngh(is)
          CALL k_beta_species(ik, is, iv, beta)
          DO ia = 1, nat
            isa = isa0 + ia
            coeff(ia, 1:nvec) = wsg(is, iv) * proj(isa, iv, 1:nvec)
          END DO
          CALL ZGEMM('N', 'N', nloc, nvec, nat, (1.0_dp, 0.0_dp), &
               beta, ngkx_l, coeff, nat, (1.0_dp, 0.0_dp), hpsi, ngkx_l)
        END DO
        DEALLOCATE(beta, coeff)
      END IF
      isa0 = isa0 + nat
    END DO
  END SUBROUTINE add_nl_kb

  SUBROUTINE add_nl_upf(ik, nvec, proj, hpsi)
    USE kpoint_types, ONLY: ngk_l, ngkx_l
    USE ions_types, ONLY: atom_p_sp, hlsg, lfval, lpval, sp_t, upf_ngh, upf_nghtol
    USE pseudopotential_k, ONLY: k_beta_species
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, nvec
    COMPLEX(dp), INTENT(IN) :: proj(:, :, :)
    COMPLEX(dp), INTENT(INOUT) :: hpsi(ngkx_l, nvec)
    INTEGER :: is, iv, jv, ia, isa, isa0, nloc, nat
    INTEGER :: l, ki, li, l2, lj, kj
    COMPLEX(dp), ALLOCATABLE :: beta(:, :), coeff(:, :)

    nloc = ngk_l(ik)
    IF (nloc < 1 .OR. nvec < 1) RETURN
    isa0 = 0
    DO is = 1, sp_t
      nat = atom_p_sp(is)
      IF (nat > 0) THEN
        ALLOCATE(beta(ngkx_l, nat), coeff(nat, nvec))
        DO iv = 1, upf_ngh(is)
          l = upf_nghtol(iv, is) + 1
          ki = lfval(iv, is)
          li = lpval(iv, is)
          coeff = (0.0_dp, 0.0_dp)
          DO jv = 1, upf_ngh(is)
            l2 = upf_nghtol(jv, is) + 1
            lj = lpval(jv, is)
            IF (l == l2 .AND. li == lj) THEN
              kj = lfval(jv, is)
              DO ia = 1, nat
                isa = isa0 + ia
                coeff(ia, 1:nvec) = coeff(ia, 1:nvec) &
                     + proj(isa, jv, 1:nvec) * hlsg(ki, kj, l, is)
              END DO
            END IF
          END DO
          CALL k_beta_species(ik, is, iv, beta)
          CALL ZGEMM('N', 'N', nloc, nvec, nat, (1.0_dp, 0.0_dp), &
               beta, ngkx_l, coeff, nat, (1.0_dp, 0.0_dp), hpsi, ngkx_l)
        END DO
        DEALLOCATE(beta, coeff)
      END IF
      isa0 = isa0 + nat
    END DO
  END SUBROUTINE add_nl_upf

  FUNCTION SIZE_ATOM() RESULT(n)
    USE ions_types, ONLY: atom_t
    INTEGER :: n
    n = atom_t
  END FUNCTION SIZE_ATOM

  FUNCTION SIZE_NPROJ() RESULT(n)
    USE ions_types, ONLY: l_upf, nghmax, upf_nghmax
    INTEGER :: n
    IF (l_upf) THEN
      n = upf_nghmax
    ELSE
      n = nghmax
    END IF
    IF (n < 1) n = 1
  END FUNCTION SIZE_NPROJ

END MODULE apply_h_k_mod
