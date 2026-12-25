! -----------------------------------------------------------------------------
! K2 nonlocal projectors on the compact |k+G| basis.
!
! Purpose
!   Build beta_g_k and the complex projections beta_psi_k. The Gamma arrays beta_g and
!   beta_psi keep their type and shape. The common phase exp(-i k.R) is omitted.
!
! Public routines
!   build_twnl_k   — radial spline and Ylm at k+G, every k
!   k_beta_species — beta(m) for one channel and one species
!   k_project      — p = <beta|psi>, summed over ranks
!
! Spec sections: 5.4, section 6.
! -----------------------------------------------------------------------------
MODULE pseudopotential_k
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  USE kpoint_types
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: build_twnl_k, k_beta_species, k_project

CONTAINS

  !==========================================================================
  ! build_twnl_k
  !--------------------------------------------------------------------------
  ! Purpose: beta_g_k(m,iv,is,ik) = Ylm(k+G_m) * f(|k+G_m|) / sqrt(Omega).
  ! Equation (5.4): the radial table is the existing wns spline. Its abscissa
  !   is |k+G|^2 in (2*pi/a)**2, the same coordinate as ggng and Gcutoff%pw.
  !   The Ylm channel is nghcom (KB) or LPVAL (UPF), as in nlpro / upf_nlpro.
  ! Arguments: none. Reads igk, hgk, xk, gvec, wns, cell_volume.
  ! Parallelisation: local. No MPI. Each rank fills its own rows.
  ! Spec section: 5.4.
  !==========================================================================
  SUBROUTINE build_twnl_k()
    USE max_parameter_pp, ONLY: nspln
    USE cell_types, ONLY: cell_volume, Gcutoff, gvec, ngpw_l
    USE cell_opt_types, ONLY: radial_g_margin
    USE ions_types, ONLY: l_upf, LPVAL, ngh, nghcom, nghmax, sp_t, upf_ngh, &
         upf_nghmax, wns
    USE mympi, ONLY: MPI_GlobSumI2s
    USE parallel_env, ONLY: ionode
    IMPLICIT NONE
    INTEGER :: ik, is, iv, nch, lp, m, nloc, nproj, bad
    REAL(dp) :: vol, gcut
    REAL(dp), ALLOCATABLE :: ggng(:), q2(:), hcopy(:), grad(:,:), ylm(:), radial(:)
    REAL(dp) :: gv(3)

    IF (nkpt < 1 .OR. ngkx_l < 1 .OR. sp_t < 1) RETURN
    IF (l_upf) THEN
      nproj = upf_nghmax
    ELSE
      nproj = nghmax
    END IF
    IF (nproj < 1) nproj = 1
    IF (ALLOCATED(beta_g_k)) DEALLOCATE(beta_g_k)
    ALLOCATE(beta_g_k(ngkx_l, nproj, sp_t, nkpt))
    beta_g_k = 0.0_dp

    gcut = Gcutoff%pw * radial_g_margin
    vol = 1.0_dp / SQRT(cell_volume)
    ALLOCATE(ggng(nspln))
    DO m = 1, nspln
      ggng(m) = (m - 1) * gcut / REAL(nspln - 1, dp)
    END DO

    bad = 0
    DO ik = 1, nkpt
      nloc = ngk_l(ik)
      IF (nloc < 1) CYCLE
      ALLOCATE(grad(3, nloc), q2(nloc), hcopy(nloc), ylm(nloc), radial(nloc))
      DO m = 1, nloc
        gv = k_g_of_slot(igk(m, ik), ngpw_l, gvec)
        grad(:, m) = xk(:, ik) + gv
        q2(m) = DOT_PRODUCT(grad(:, m), grad(:, m))
        ! The active set satisfies |k+G|^2 <= Gcut. A roundoff step past the
        ! last spline node is pulled back onto that node. Anything further
        ! is a real basis error and stops the run.
        IF (q2(m) > ggng(nspln)) THEN
          IF (q2(m) > ggng(nspln) + 1.0e-8_dp) bad = 1
          q2(m) = ggng(nspln)
        END IF
      END DO
      IF (l_upf) THEN
        nch_loop: DO is = 1, sp_t
          nch = upf_ngh(is)
          DO iv = 1, nch
            lp = LPVAL(iv, is)
            hcopy = q2
            CALL compute_yL(lp, nloc, hcopy, grad, ylm)
            CALL spline_inter(nspln, ggng, wns(1, iv, is), q2, radial, nloc)
            beta_g_k(1:nloc, iv, is, ik) = ylm(1:nloc) * vol * radial(1:nloc)
          END DO
        END DO nch_loop
      ELSE
        DO is = 1, sp_t
          nch = ngh(is)
          DO iv = 1, nch
            lp = nghcom(iv, is)
            hcopy = q2
            CALL compute_yL(lp, nloc, hcopy, grad, ylm)
            CALL spline_inter(nspln, ggng, wns(1, iv, is), q2, radial, nloc)
            beta_g_k(1:nloc, iv, is, ik) = ylm(1:nloc) * vol * radial(1:nloc)
          END DO
        END DO
      END IF
      DEALLOCATE(grad, q2, hcopy, ylm, radial)
    END DO

    CALL MPI_GlobSumI2s(bad)
    IF (bad /= 0) THEN
      IF (ionode) WRITE(6, '(A)') &
           'K2: active |k+G|^2 lies above the radial spline table'
      STOP
    END IF
    DEALLOCATE(ggng)
  END SUBROUTINE build_twnl_k

  !==========================================================================
  ! k_beta_species
  !--------------------------------------------------------------------------
  ! Purpose: beta for channel iv of every atom of species is, at k point ik.
  ! Equation (5.4): beta(m) = (-i)**l * beta_g_k(m) * sf(m).
  !   l = nghtol (KB) or upf_nghtol (UPF). sf is eigr_pw on a +G slot and
  !   conj(eigr_pw) on a -G slot. Rows m > ngk_l(ik) are left untouched.
  ! Arguments:
  !   ik, is, iv   intent(in)   k point, species, projector channel
  !   beta(ngkx_l, atom_p_sp(is))  intent(out)  active rows filled
  ! Parallelisation: local. No MPI.
  ! Spec section: 5.4.
  !==========================================================================
  SUBROUTINE k_beta_species(ik, is, iv, beta)
    USE cell_types, ONLY: ngpw_l
    USE ions_types, ONLY: atom_p_sp, eigr_pw, l_upf, nghtol, upf_nghtol
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, is, iv
    COMPLEX(dp), INTENT(OUT) :: beta(ngkx_l, *)
    INTEGER :: ia, isa, isa0, m, nloc, slot, lang
    COMPLEX(dp) :: phase, sf

    nloc = ngk_l(ik)
    beta(1:ngkx_l, 1:atom_p_sp(is)) = (0.0_dp, 0.0_dp)
    IF (nloc < 1) RETURN
    IF (l_upf) THEN
      lang = upf_nghtol(iv, is)
    ELSE
      lang = nghtol(iv, is)
    END IF
    phase = k_phase(lang)
    isa0 = 0
    DO ia = 1, is - 1
      isa0 = isa0 + atom_p_sp(ia)
    END DO
    DO ia = 1, atom_p_sp(is)
      isa = isa0 + ia
      DO m = 1, nloc
        slot = igk(m, ik)
        IF (slot <= ngpw_l) THEN
          sf = eigr_pw(slot, isa)
        ELSE
          sf = CONJG(eigr_pw(slot - ngpw_l, isa))
        END IF
        beta(m, ia) = phase * beta_g_k(m, iv, is, ik) * sf
      END DO
    END DO
  END SUBROUTINE k_beta_species

  !==========================================================================
  ! k_project
  !--------------------------------------------------------------------------
  ! Purpose: complex projector overlaps for the vectors passed in.
  ! Equation (5.4): p(isa,iv,n) = sum_m conj(beta(m)) * c_n(m), then MPI sum.
  !   The last dimension is nvec, the count fnl receives, which is nstate
  !   when the vectors are the orbitals.
  ! Arguments:
  !   ik     intent(in)   k point
  !   nvec   intent(in)   number of vectors
  !   psi(ngkx_l, nvec)  intent(in)   rows 1:ngk_l(ik) are the coefficients
  !   proj(atom_t, nproj, nvec) intent(out)  summed over ranks
  ! Parallelisation: local ZGEMM, then MPI_GlobSumC2 on the whole proj array.
  ! Spec section: 5.4.
  !==========================================================================
  SUBROUTINE k_project(ik, nvec, psi, proj)
    USE ions_types, ONLY: atom_p_sp, atom_t, l_upf, ngh, sp_t, upf_ngh, &
         nghmax, upf_nghmax
    USE mympi, ONLY: MPI_GlobSumC2
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, nvec
    COMPLEX(dp), INTENT(IN) :: psi(ngkx_l, nvec)
    COMPLEX(dp), INTENT(OUT) :: proj(:, :, :)
    INTEGER :: is, iv, nch, nat, nloc, nproj, isa0
    COMPLEX(dp), ALLOCATABLE :: beta(:, :), block(:, :)

  CALL tm_start(TM_K_PROJECT)   ! timing
    IF (l_upf) THEN
      nproj = upf_nghmax
    ELSE
      nproj = nghmax
    END IF
    IF (nproj < 1) nproj = 1
    IF (ALLOCATED(beta_psi_k)) DEALLOCATE(beta_psi_k)
    ALLOCATE(beta_psi_k(atom_t, nproj, nvec))
    proj = (0.0_dp, 0.0_dp)
    beta_psi_k = (0.0_dp, 0.0_dp)
    nloc = ngk_l(ik)
    isa0 = 0
    DO is = 1, sp_t
      IF (l_upf) THEN
        nch = upf_ngh(is)
      ELSE
        nch = ngh(is)
      END IF
      nat = atom_p_sp(is)
      IF (nat > 0 .AND. nch > 0 .AND. nloc > 0 .AND. nvec > 0) THEN
        ALLOCATE(beta(ngkx_l, nat), block(nat, nvec))
        DO iv = 1, nch
          CALL k_beta_species(ik, is, iv, beta)
          CALL ZGEMM('C', 'N', nat, nvec, nloc, (1.0_dp, 0.0_dp), &
               beta, ngkx_l, psi, ngkx_l, (0.0_dp, 0.0_dp), block, nat)
          proj(isa0 + 1:isa0 + nat, iv, 1:nvec) = block(:, 1:nvec)
        END DO
        DEALLOCATE(beta, block)
      END IF
      isa0 = isa0 + nat
    END DO
    CALL MPI_GlobSumC2(proj, SIZE(proj))
    beta_psi_k = proj
  CALL tm_stop(TM_K_PROJECT)   ! timing
  END SUBROUTINE k_project

  ! Cartesian G of a slot. +G from the half-sphere list, -G is its negative.
  FUNCTION k_g_of_slot(slot, ngpw_l_in, gvec) RESULT(g)
    INTEGER, INTENT(IN) :: slot, ngpw_l_in
    REAL(dp), INTENT(IN) :: gvec(3, *)
    REAL(dp) :: g(3)
    IF (slot <= ngpw_l_in) THEN
      g = gvec(:, slot)
    ELSE
      g = -gvec(:, slot - ngpw_l_in)
    END IF
  END FUNCTION k_g_of_slot

  ! (-i)**l with l = nghtol. l = 0 returns 1.
  FUNCTION k_phase(lang) RESULT(phase)
    INTEGER, INTENT(IN) :: lang
    COMPLEX(dp) :: phase
    INTEGER :: i
    phase = (1.0_dp, 0.0_dp)
    DO i = 1, lang
      phase = (0.0_dp, -1.0_dp) * phase
    END DO
  END FUNCTION k_phase

END MODULE pseudopotential_k
