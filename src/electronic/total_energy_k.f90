! -----------------------------------------------------------------------------
! K3 energies on the k path.
!
! Purpose
!   The orbital-dependent energy terms with k points (kinetic, non-local
!   pseudopotential), the total energy assembled from them and from the
!   unchanged density-side routines, and the number of Ewald image shells.
!
! Public routines
!   k_ewald_shells — nlp from the cell (5.12)
!   pp_energy_k    — eloc and enl (k counterpart of pp_energy)
!   e_ke_k         — kinetic energy
!   e_total_k      — total energy (k counterpart of e_total)
!
! Public data
!   ewald_h_min, ewald_r_c, ewald_r_max — the lengths used by k_ewald_shells
!
! Spec sections: 5.6, 5.12.
! -----------------------------------------------------------------------------
MODULE total_energy_k
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: k_ewald_shells, pp_energy_k, e_ke_k, e_total_k
  PUBLIC :: ewald_h_min, ewald_r_c, ewald_r_max

  REAL(dp) :: ewald_h_min = 0.0_dp
  REAL(dp) :: ewald_r_c = 0.0_dp
  REAL(dp) :: ewald_r_max = 0.0_dp

CONTAINS

  !==========================================================================
  ! k_ewald_shells
  !--------------------------------------------------------------------------
  ! Purpose: set nlp, the number of image shells of the Ewald real-space sum
  !   in e_sr, for both the Gamma path and the k path. e_sr sums the images
  !   ix*a_1 + iy*a_2 + iz*a_3 with ix, iy, iz = -nlp..nlp.
  ! Equation (5.12):
  !   R_c   = 6*rc, rc = sqrt(2)*raggio
  !   h_i   = Omega / |a_j x a_k|  (i, j, k cyclic), h_min = min(h_1,h_2,h_3)
  !   r_max = 0.5*(|a_1| + |a_2| + |a_3|)
  !   nlp   = ceiling((R_c + r_max)/h_min)
  !   a_i = a_cell(:,i).
  ! Arguments: none. Reads a_cell, cell_volume, raggio. Writes nlp and the
  !   module values ewald_h_min, ewald_r_c, ewald_r_max.
  ! Parallelisation: local, the same on every rank. The ionode prints.
  ! Spec section: 5.12. Called on both paths (D8 = b, exception E2).
  !==========================================================================
  SUBROUTINE k_ewald_shells()
    USE cell_types, ONLY: a_cell, cell_volume, nlp
    USE ions_types, ONLY: raggio
    USE parallel_env, ONLY: ionode
    IMPLICIT NONE
    REAL(dp) :: a1(3), a2(3), a3(3), h(3)

    a1 = a_cell(1:3, 1)
    a2 = a_cell(1:3, 2)
    a3 = a_cell(1:3, 3)
    h(1) = cell_volume / k_norm3(k_cross3(a2, a3))
    h(2) = cell_volume / k_norm3(k_cross3(a3, a1))
    h(3) = cell_volume / k_norm3(k_cross3(a1, a2))
    ewald_h_min = MINVAL(h)
    ewald_r_c = 6.0_dp * SQRT(2.0_dp) * raggio
    ewald_r_max = 0.5_dp * (k_norm3(a1) + k_norm3(a2) + k_norm3(a3))
    nlp = CEILING((ewald_r_c + ewald_r_max) / ewald_h_min)
    IF (ionode) THEN
      WRITE(6, '(A,I4,A,F12.6,A,F12.6,A)') ' Ewald image shells: nlp =', nlp, &
           '   h_min =', ewald_h_min, ' bohr   R_c =', ewald_r_c, ' bohr'
    END IF
  END SUBROUTINE k_ewald_shells

  FUNCTION k_cross3(u, v) RESULT(w)
    REAL(dp), INTENT(IN) :: u(3), v(3)
    REAL(dp) :: w(3)
    w(1) = u(2)*v(3) - u(3)*v(2)
    w(2) = u(3)*v(1) - u(1)*v(3)
    w(3) = u(1)*v(2) - u(2)*v(1)
  END FUNCTION k_cross3

  FUNCTION k_norm3(u) RESULT(r)
    REAL(dp), INTENT(IN) :: u(3)
    REAL(dp) :: r
    r = SQRT(u(1)*u(1) + u(2)*u(2) + u(3)*u(3))
  END FUNCTION k_norm3

  !==========================================================================
  ! pp_energy_k
  !--------------------------------------------------------------------------
  ! Purpose: local and non-local pseudopotential energies on the k path.
  ! Equation:
  !   eloc: the density expression of pp_energy, unchanged
  !         el = sum_G eigrxvps(G)*conj(rho_g(G)) (G = 0 weighted 0.5),
  !         eloc = 2*Re(el)*Omega
  !   (5.6) enl = sum_k w_k sum_n f_n sum D * conj(p) * p, with the complex
  !         projections p of 5.4 and D = wsg (KB) or hlsg (UPF) as in
  !         pp_energy. The UPF pair (iv, jv) with iv /= jv counts
  !         2*Re(conj(p_iv)*p_jv).
  ! Arguments: none. Reads rho_g, orb_k, wk, occ. Writes eloc, enl.
  ! Parallelisation: el is summed over ranks of the CP group. k_project
  !   returns projections already summed over that group. With k pools only
  !   owned k enter enl, which is then summed on cp_inter_grp. eloc comes
  !   from the density and is not summed again.
  ! Spec section: 5.4, 5.6, D6, K8.
  !==========================================================================
  SUBROUTINE pp_energy_k()
    USE kpoint_types, ONLY: orb_k, nkpt, wk
    USE cell_types, ONLY: cell_volume, g0_stat, ngrho_l
    USE electronic_state, ONLY: eloc, enl, nstate, occ, rho_g
    USE ions_types, ONLY: atom_p_sp, atom_t, eigrxvps, hlsg, l_upf, lfval, lpval, &
         ngh, nghmax, sp_t, upf_ngh, upf_nghmax, upf_nghtol, wsg
    USE pseudopotential_k, ONLY: k_project
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: cp_inter_grp, n_cp_grps
    USE mympi, ONLY: MPI_GlobSumC2s, MPI_GlobSumR2s
    IMPLICIT NONE
    INTEGER :: ig, ig_s, ik, n, is, iv, jv, ia, isa, isa0, nproj
    INTEGER :: l, l2, ki, kj, li, lj
    REAL(dp) :: sum_k, sum_p
    COMPLEX(dp) :: el
    COMPLEX(dp), ALLOCATABLE :: proj(:, :, :)

  CALL tm_start(TM_PP_ENERGY_K)   ! timing
    IF (g0_stat) THEN
      el = 0.5_dp * eigrxvps(1) * CONJG(rho_g(1, 1))
      ig_s = 2
    ELSE
      el = (0.0_dp, 0.0_dp)
      ig_s = 1
    END IF
    DO ig = ig_s, ngrho_l
      el = el + eigrxvps(ig) * CONJG(rho_g(ig, 1))
    END DO
    CALL MPI_GlobSumC2s(el)
    eloc = 2.0_dp * REAL(el, dp) * cell_volume

    IF (l_upf) THEN
      nproj = upf_nghmax
    ELSE
      nproj = nghmax
    END IF
    IF (nproj < 1) nproj = 1
    ALLOCATE(proj(atom_t, nproj, nstate))

    enl = 0.0_dp
    DO ik = 1, nkpt
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) CYCLE
      END IF
      CALL k_project(ik, nstate, orb_k(:, :, ik), proj)
      sum_k = 0.0_dp
      isa0 = 0
      DO is = 1, sp_t
        IF (.NOT. l_upf) THEN
          DO iv = 1, ngh(is)
            sum_p = 0.0_dp
            DO n = 1, nstate
              DO ia = 1, atom_p_sp(is)
                isa = isa0 + ia
                sum_p = sum_p + occ(n) * REAL(CONJG(proj(isa, iv, n)) * proj(isa, iv, n), dp)
              END DO
            END DO
            sum_k = sum_k + wsg(is, iv) * sum_p
          END DO
        ELSE
          DO iv = 1, upf_ngh(is)
            l = upf_nghtol(iv, is) + 1
            ki = lfval(iv, is)
            li = lpval(iv, is)
            DO jv = iv, upf_ngh(is)
              l2 = upf_nghtol(jv, is) + 1
              lj = lpval(jv, is)
              IF (l2 == l .AND. li == lj) THEN
                kj = lfval(jv, is)
                sum_p = 0.0_dp
                DO n = 1, nstate
                  IF (occ(n) == 0.0_dp) CYCLE
                  DO ia = 1, atom_p_sp(is)
                    isa = isa0 + ia
                    sum_p = sum_p + occ(n) * REAL(CONJG(proj(isa, iv, n)) * proj(isa, jv, n), dp)
                  END DO
                END DO
                IF (iv /= jv) sum_p = 2.0_dp * sum_p
                sum_k = sum_k + sum_p * hlsg(ki, kj, l, is)
              END IF
            END DO
          END DO
        END IF
        isa0 = isa0 + atom_p_sp(is)
      END DO
      enl = enl + wk(ik) * sum_k
    END DO
    IF (n_cp_grps > 1) CALL MPI_GlobSumR2s(enl, cp_inter_grp)
    DEALLOCATE(proj)
  CALL tm_stop(TM_PP_ENERGY_K)   ! timing
  END SUBROUTINE pp_energy_k

  !==========================================================================
  ! e_ke_k
  !--------------------------------------------------------------------------
  ! Purpose: kinetic energy on the k path.
  ! Equation (5.6): eke = sum_k w_k sum_n f_n sum_m 0.5*twopibya2*hgk(m,ik)
  !   * |c_nk(m)|**2. No factor 2: both halves are stored.
  ! Arguments: none. Reads orb_k, hgk, wk, occ. Writes eke.
  ! Parallelisation: local sum over m, then one MPI sum on the CP group.
  !   With k pools only owned k are included, then eke is summed on
  !   cp_inter_grp.
  ! Spec section: 5.2, 5.6, D6, K8.
  !==========================================================================
  SUBROUTINE e_ke_k()
    USE kpoint_types, ONLY: orb_k, hgk, ngk_l, nkpt, wk
    USE cell_types, ONLY: twopibya2
    USE electronic_state, ONLY: eke, nstate, occ
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: cp_inter_grp, n_cp_grps
    USE mympi, ONLY: MPI_GlobSumR2s
    IMPLICIT NONE
    INTEGER :: ik, n, m
    REAL(dp) :: ekin

  CALL tm_start(TM_E_KE_K)   ! timing
    eke = 0.0_dp
    DO ik = 1, nkpt
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) CYCLE
      END IF
      DO n = 1, nstate
        ekin = 0.0_dp
        DO m = 1, ngk_l(ik)
          ekin = ekin + hgk(m, ik) * REAL(CONJG(orb_k(m, n, ik)) * orb_k(m, n, ik), dp)
        END DO
        eke = eke + wk(ik) * occ(n) * ekin
      END DO
    END DO
    eke = 0.5_dp * twopibya2 * eke
    CALL MPI_GlobSumR2s(eke)
    IF (n_cp_grps > 1) CALL MPI_GlobSumR2s(eke, cp_inter_grp)
  CALL tm_stop(TM_E_KE_K)   ! timing
  END SUBROUTINE e_ke_k

  !==========================================================================
  ! e_total_k
  !--------------------------------------------------------------------------
  ! Purpose: total energy on the k path. k counterpart of e_total for
  !   semilocal functionals.
  ! Equation (5.6): etotal = enl + eloc + eke + exc + estat,
  !   estat = Re(eh)*Omega + esr - eself. eh, esr, eself and exc come from
  !   the unchanged routines e_hartree, e_sr and e_xc (density only). enl and
  !   eloc are set by pp_energy_k before this call, as pp_energy does on Gamma.
  !   When hfx_scale > 0, ehfx was set by e_hfx_k and is added to exc and
  !   etotal, the same two additions e_total makes after e_hfx.
  ! Arguments: none.
  ! Parallelisation: that of the called routines.
  ! Spec section: 5.6, 5.8.
  !==========================================================================
  SUBROUTINE e_total_k()
    USE cell_types, ONLY: cell_volume
    USE electronic_state, ONLY: eh, ehfx, eke, eloc, enl, eself, esr, estat, etotal, &
         exc, hfx_scale
    USE parallel_env, ONLY: debug, ionode
    USE total_energy, ONLY: e_hartree, e_sr, e_xc
    IMPLICIT NONE

  CALL tm_start(TM_E_TOTAL_K)   ! timing
    CALL e_hartree
    CALL e_sr
    estat = (REAL(eh, dp) * cell_volume) + esr - REAL(eself, dp)
    CALL e_ke_k
    CALL e_xc
    etotal = enl + REAL(eloc, dp) + eke + exc + estat
    IF (hfx_scale > 0.0_dp) THEN
      exc = exc + ehfx
      etotal = etotal + ehfx
    ELSE
      ehfx = 0.0_dp
    END IF
    ! Same XC line e_total writes when DEBUG is on: semilocal exc, ehfx removed.
    ! eprint later writes exc with ehfx included. K6-a reads both.
    IF (ionode .AND. debug .AND. hfx_scale > 0.0_dp) THEN
      WRITE(*, '(1A,A30,A2,T38,F15.10,A5)') '#', 'EXCHANGE CORRELATION ENERGY', &
           '=', exc - ehfx, 'A.U.'
    END IF
  CALL tm_stop(TM_E_TOTAL_K)   ! timing
  END SUBROUTINE e_total_k

END MODULE total_energy_k
