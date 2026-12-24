! -----------------------------------------------------------------------------
! K4 nonlocal ionic forces on the k path.
!
! Purpose
!   Derivative of the nonlocal energy (5.6) with respect to the ionic
!   coordinates. The local and Ewald pieces stay in local_pp_forces and e_sr.
!   This module does not zero force: the caller has already run e_sr.
!
! Public routines
!   k_dproject — dp/dR of the 5.4 projectors
!   nl_forces_k — add the nonlocal force into force(:, ia, is)
!
! Spec sections: 5.4, 5.6, 5.10.
! -----------------------------------------------------------------------------
MODULE nuclear_grad_k
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: k_dproject, nl_forces_k

  LOGICAL :: dp_checked = .FALSE.

CONTAINS

  !==========================================================================
  ! k_dproject
  !--------------------------------------------------------------------------
  ! Purpose: derivative of the projector overlaps with respect to R.
  ! Equation (5.4, plan section 1): with the common phase dropped,
  !   dbeta/dR_a = (-i)**(l+1) * twopibya * G_a * beta_g_k * sf
  !              = (-i) * twopibya * G_a * beta
  !   dp_a = sum_m conj(dbeta(m)) * c(m)
  !   G_a is the signed Cartesian component of the slot's own G. The half-sphere
  !   factor 2 and the G=0 half weight of D_FNL are not used.
  ! Arguments:
  !   ik     intent(in)   k point
  !   nvec   intent(in)   number of vectors
  !   psi(ngkx_l, nvec)  intent(in)   rows 1:ngk_l(ik)
  !   dproj(atom_t, nproj, 3, nvec) intent(out)  summed over ranks
  ! Parallelisation: local ZGEMM over ngk_l rows, then MPI_GlobSumC2.
  ! Spec section: 5.4, 5.10.
  !==========================================================================
  SUBROUTINE k_dproject(ik, nvec, psi, dproj)
    USE kpoint_types, ONLY: igk, ngk_l, ngkx_l
    USE cell_types, ONLY: gvec, ngpw_l, twopibya
    USE ions_types, ONLY: atom_p_sp, l_upf, ngh, nghmax, sp_t, upf_ngh, upf_nghmax
    USE pseudopotential_k, ONLY: k_beta_species
    USE mympi, ONLY: MPI_GlobSumC2
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, nvec
    COMPLEX(dp), INTENT(IN) :: psi(ngkx_l, nvec)
    COMPLEX(dp), INTENT(OUT) :: dproj(:, :, :, :)
    INTEGER :: is, iv, nch, nat, nloc, nproj, isa0, ia, m, slot, a
    REAL(dp) :: ga
    COMPLEX(dp) :: factor
    COMPLEX(dp), ALLOCATABLE :: beta(:, :), dbeta(:, :), block(:, :)

  CALL tm_start(TM_K_DPROJECT)   ! timing
    IF (l_upf) THEN
      nproj = upf_nghmax
    ELSE
      nproj = nghmax
    END IF
    IF (nproj < 1) nproj = 1
    dproj = (0.0_dp, 0.0_dp)
    nloc = ngk_l(ik)
    IF (nloc < 1 .OR. nvec < 1) THEN
      CALL MPI_GlobSumC2(dproj, SIZE(dproj))
  CALL tm_stop(TM_K_DPROJECT)   ! timing
      RETURN
    END IF
    factor = (0.0_dp, -1.0_dp) * twopibya
    isa0 = 0
    DO is = 1, sp_t
      IF (l_upf) THEN
        nch = upf_ngh(is)
      ELSE
        nch = ngh(is)
      END IF
      nat = atom_p_sp(is)
      IF (nat > 0 .AND. nch > 0) THEN
        ALLOCATE(beta(ngkx_l, nat), dbeta(ngkx_l, nat), block(nat, nvec))
        DO iv = 1, nch
          CALL k_beta_species(ik, is, iv, beta)
          DO a = 1, 3
            dbeta = (0.0_dp, 0.0_dp)
            DO ia = 1, nat
              DO m = 1, nloc
                slot = igk(m, ik)
                IF (slot <= ngpw_l) THEN
                  ga = gvec(a, slot)
                ELSE
                  ga = -gvec(a, slot - ngpw_l)
                END IF
                dbeta(m, ia) = factor * ga * beta(m, ia)
              END DO
            END DO
            CALL ZGEMM('C', 'N', nat, nvec, nloc, (1.0_dp, 0.0_dp), &
                 dbeta, ngkx_l, psi, ngkx_l, (0.0_dp, 0.0_dp), block, nat)
            dproj(isa0 + 1:isa0 + nat, iv, a, 1:nvec) = block(:, 1:nvec)
          END DO
        END DO
        DEALLOCATE(beta, dbeta, block)
      END IF
      isa0 = isa0 + nat
    END DO
    CALL MPI_GlobSumC2(dproj, SIZE(dproj))
  CALL tm_stop(TM_K_DPROJECT)   ! timing
  END SUBROUTINE k_dproject

  !==========================================================================
  ! nl_forces_k
  !--------------------------------------------------------------------------
  ! Purpose: add the nonlocal Hellmann-Feynman force. Does not zero force.
  ! Equation (5.6, 5.10): for one KB channel,
  !   F_a -= sum_k w_k sum_n f_n * 2*wsg * Re(conj(p)*dp_a)
  !   UPF, every ordered pair with the same l and the same m:
  !   F_a -= sum_k w_k * 2*f_n * hlsg(ki,kj,l,is) * Re(conj(p_jv)*dp_iv,a)
  !   Bands outside state_range, and |f_n| <= 1e-12, contribute nothing.
  !   The sum over ranks is done by the caller (geom_opt_lbfgs).
  ! Arguments: none. Reads orb_k, wk, occ. Adds into force.
  ! Parallelisation: k_project and k_dproject sum p and dp on the CP group.
  !   Each rank adds only the bands it owns, as NLFOR does. With one group
  !   the addition goes straight into force. With k pools only owned k are
  !   added, into a separate array summed on cp_inter_grp and then added to
  !   force. The within-group band sum stays with the caller.
  ! Spec section: 5.6, 5.10, D6, K8.
  !==========================================================================
  SUBROUTINE nl_forces_k()
    USE kpoint_types, ONLY: orb_k, nkpt, wk
    USE parallel_env, ONLY: cp_inter_grp, icpu, ionode, n_cp_grps
    USE electronic_state, ONLY: nstate, occ
    USE ions_types, ONLY: atom_p_sp, atom_t, force, hlsg, lfval, lpval, l_upf, &
         ngh, nghmax, sp_t, state_range, upf_ngh, upf_nghmax, upf_nghtol, wsg
    USE pseudopotential_k, ONLY: k_project
    USE kpoints, ONLY: k_pool_owns
    USE mympi, ONLY: MPI_GlobSumR2On
    IMPLICIT NONE
    INTEGER :: ik, n, is, ia, iv, jv, isa, isa0, a, nproj, l, l2, ki, kj, li, lj
    REAL(dp) :: weight, temp, tt, prod
    REAL(dp), ALLOCATABLE, TARGET :: fnl(:, :, :)
    REAL(dp), POINTER :: fadd(:, :, :)
    COMPLEX(dp), ALLOCATABLE :: proj(:, :, :), dproj(:, :, :, :)

  CALL tm_start(TM_NL_FORCES_K)   ! timing
    IF (.NOT. ASSOCIATED(force)) THEN
      IF (ionode) WRITE(6, '(A)') 'nl_forces_k: force is not allocated; e_sr must run first'
      STOP
    END IF
    IF (l_upf) THEN
      nproj = upf_nghmax
    ELSE
      nproj = nghmax
    END IF
    IF (nproj < 1) nproj = 1
    ALLOCATE(proj(atom_t, nproj, nstate), dproj(atom_t, nproj, 3, nstate))

    CALL k_dp_handcheck(nproj)

    IF (n_cp_grps > 1) THEN
      ALLOCATE(fnl(SIZE(force, 1), SIZE(force, 2), SIZE(force, 3)))
      fnl = 0.0_dp
      fadd => fnl
    ELSE
      fadd => force
    END IF

    DO ik = 1, nkpt
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) CYCLE
      END IF
      CALL k_project(ik, nstate, orb_k(:, :, ik), proj)
      CALL k_dproject(ik, nstate, orb_k(:, :, ik), dproj)
      isa0 = 0
      DO is = 1, sp_t
        IF (.NOT. l_upf) THEN
          DO iv = 1, ngh(is)
            temp = 2.0_dp * wsg(is, iv)
            DO n = state_range(icpu, 1), state_range(icpu, 2)
              weight = occ(n)
              IF (ABS(weight) > 1.0e-12_dp) THEN
                DO ia = 1, atom_p_sp(is)
                  isa = isa0 + ia
                  DO a = 1, 3
                    prod = REAL(CONJG(proj(isa, iv, n)) * dproj(isa, iv, a, n), dp)
                    fadd(a, ia, is) = fadd(a, ia, is) - wk(ik) * temp * weight * prod
                  END DO
                END DO
              END IF
            END DO
          END DO
        ELSE
          DO iv = 1, upf_ngh(is)
            l = upf_nghtol(iv, is) + 1
            ki = lfval(iv, is)
            li = lpval(iv, is)
            DO jv = 1, upf_ngh(is)
              l2 = upf_nghtol(jv, is) + 1
              lj = lpval(jv, is)
              IF (l2 == l .AND. li == lj) THEN
                kj = lfval(jv, is)
                DO n = state_range(icpu, 1), state_range(icpu, 2)
                  weight = occ(n)
                  IF (ABS(weight) > 1.0e-12_dp) THEN
                    tt = 2.0_dp * weight * hlsg(ki, kj, l, is)
                    DO ia = 1, atom_p_sp(is)
                      isa = isa0 + ia
                      DO a = 1, 3
                        prod = REAL(CONJG(proj(isa, jv, n)) * dproj(isa, iv, a, n), dp)
                        fadd(a, ia, is) = fadd(a, ia, is) - wk(ik) * tt * prod
                      END DO
                    END DO
                  END IF
                END DO
              END IF
            END DO
          END DO
        END IF
        isa0 = isa0 + atom_p_sp(is)
      END DO
    END DO
    IF (n_cp_grps > 1) THEN
      CALL MPI_GlobSumR2On(fnl, SIZE(fnl), cp_inter_grp)
      force = force + fnl
      DEALLOCATE(fnl)
    END IF
    DEALLOCATE(proj, dproj)
  CALL tm_stop(TM_NL_FORCES_K)   ! timing
  END SUBROUTINE nl_forces_k

  ! Finite difference of p at h = 1e-6 bohr against k_dproject. Runs only when
  ! AMDKIIT_K4_DPCHECK=1, once. This is the check that the derivative uses the
  ! slot's own G: a (k+G) factor would leave an error of size |twopibya*k*p|.
  SUBROUTINE k_dp_handcheck(nproj)
    USE kpoint_types, ONLY: orb_k, ngkx_l, nkpt
    USE parallel_env, ONLY: ionode
    USE electronic_state, ONLY: nstate
    USE ions_types, ONLY: atom_p_sp, atom_t, atco, eigr, eigr_pw, eigrxrhos, eigrxvps, sp_t
    USE pseudopotential_k, ONLY: k_project
    USE exp_igr, ONLY: exp_igrxfactor
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nproj
    CHARACTER(LEN=8) :: env
    INTEGER :: length, status, ik, is, ia, a, n, iv
    REAL(dp) :: h, worst, diff
    REAL(dp), ALLOCATABLE :: saved(:, :, :)
    COMPLEX(dp), ALLOCATABLE :: dproj(:, :, :, :), p_plus(:, :, :), p_minus(:, :, :)

    IF (dp_checked) RETURN
    dp_checked = .TRUE.
    CALL GET_ENVIRONMENT_VARIABLE('AMDKIIT_K4_DPCHECK', env, length, status)
    IF (.NOT. (status == 0 .AND. length >= 1 .AND. env(1:1) == '1')) RETURN

    h = 1.0e-6_dp
    worst = 0.0_dp
    ALLOCATE(saved(3, SIZE(atco, 2), SIZE(atco, 3)))
    saved = atco
    ALLOCATE(dproj(atom_t, nproj, 3, nstate))
    ALLOCATE(p_plus(atom_t, nproj, nstate), p_minus(atom_t, nproj, nstate))
    DO ik = 1, nkpt
      ! Displacements of the previous k leave atco off the saved geometry.
      IF (ik > 1) THEN
        atco = saved
        CALL k_rebuild_phase()
      END IF
      CALL k_dproject(ik, nstate, orb_k(:, :, ik), dproj)
      DO is = 1, sp_t
        DO ia = 1, atom_p_sp(is)
          DO a = 1, 3
            atco = saved
            atco(a, ia, is) = saved(a, ia, is) + h
            CALL k_rebuild_phase()
            CALL k_project(ik, nstate, orb_k(:, :, ik), p_plus)
            atco = saved
            atco(a, ia, is) = saved(a, ia, is) - h
            CALL k_rebuild_phase()
            CALL k_project(ik, nstate, orb_k(:, :, ik), p_minus)
            DO n = 1, nstate
              DO iv = 1, nproj
                diff = ABS( &
                     (p_plus(ia + k_isa0(is), iv, n) - p_minus(ia + k_isa0(is), iv, n)) / (2.0_dp * h) &
                     - dproj(ia + k_isa0(is), iv, a, n))
                IF (diff > worst) worst = diff
              END DO
            END DO
          END DO
        END DO
      END DO
    END DO
    atco = saved
    CALL k_rebuild_phase()
    IF (ionode) WRITE(6, '(A,ES12.4,A)') 'K4_DPCHECK h=1e-6 bohr  max|dp - FD(p)| = ', worst, ' 1/bohr'
    DEALLOCATE(saved, dproj, p_plus, p_minus)
    IF (worst > 1.0e-4_dp) THEN
      IF (ionode) WRITE(6, '(A)') 'K4_DPCHECK: dp does not match the finite difference of p'
      STOP
    END IF

  CONTAINS
    SUBROUTINE k_rebuild_phase()
      DEALLOCATE(eigr, eigrxrhos, eigrxvps, eigr_pw)
      CALL exp_igrxfactor()
    END SUBROUTINE k_rebuild_phase

    INTEGER FUNCTION k_isa0(is_in)
      INTEGER, INTENT(IN) :: is_in
      INTEGER :: js
      k_isa0 = 0
      DO js = 1, is_in - 1
        k_isa0 = k_isa0 + atom_p_sp(js)
      END DO
    END FUNCTION k_isa0
  END SUBROUTINE k_dp_handcheck

END MODULE nuclear_grad_k
