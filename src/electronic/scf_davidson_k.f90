! -----------------------------------------------------------------------------
! K3 Davidson SCF on the k path.
!
! Purpose
!   k-path counterpart of scf_davidson (electronic/scf_davidson.f90). Same
!   Pulay mixing and the same adaptive ethr. Each diagonalization is one call
!   of davidson_solve_k per k point. Semilocal runs call apply_H_k. A
!   closed-shell hybrid builds K_ACE once per outer iteration and the
!   callback adds it to apply_H_k. The density and the energy use the k
!   routines. The Gamma routine is not edited; the k path never calls it.
!
! Public routines
!   k_davidson_bands — add the empty Davidson bands to nstate / occ
!   scf_davidson_k   — closed-shell SCF, semilocal or hybrid
!
! Spec sections: D5, 5.5, 5.6, 5.8, 5.9, 5.10, 5.11 e, section 8 K3.
! -----------------------------------------------------------------------------
MODULE scf_davidson_k_mod
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: k_davidson_bands, scf_davidson_k

CONTAINS

  !==========================================================================
  ! k_davidson_bands
  !--------------------------------------------------------------------------
  ! Purpose: empty bands for the Davidson solver on the k path. Same count
  !   as the Gamma block in initialize. A hybrid is included. Open shell and
  !   MPI_GROUPS > 1 return without adding bands. The Gamma block is not
  !   edited and still skips hybrids.
  ! Equation: nextra = max(4, ceil(0.1*nocc)) when NBND_EXTRA is not given.
  !   nstate = nocc + nextra, occ(nocc+1:nstate) = 0. Every k point
  !   has the same number of bands.
  ! Arguments: none. Changes nstate, occ, dav%nocc, dav%nbnd_extra.
  ! Parallelisation: local. Every rank does the same.
  ! Spec section: 5.11 (definition of n_s), D5.
  !==========================================================================
  SUBROUTINE k_davidson_bands()
    USE run_control, ONLY: dav
    USE electronic_state, ONLY: open_shell, nstate, occ
    USE parallel_env, ONLY: ionode, n_cp_grps
    IMPLICIT NONE
    INTEGER :: nocc, nextra
    REAL(dp), ALLOCATABLE :: occ_tmp(:)

    IF (dav%solver /= 'davidson') RETURN
    ! Open shell and extra CP groups stay out. A hybrid uses the same empty
    ! bands as a semilocal Davidson run; ACE is built on dav%nocc only.
    IF (open_shell .OR. n_cp_grps /= 1) RETURN

    nocc = nstate
    dav%nocc = nocc
    IF (dav%nbnd_extra < 0) THEN
      nextra = MAX(4, (nocc + 9) / 10)
    ELSE
      nextra = dav%nbnd_extra
    END IF
    dav%nbnd_extra = nextra
    IF (nextra < 1) RETURN

    ALLOCATE(occ_tmp(nocc))
    occ_tmp = occ(1:nocc)
    DEALLOCATE(occ)
    ALLOCATE(occ(nocc + nextra))
    occ(1:nocc) = occ_tmp
    occ(nocc + 1:nocc + nextra) = 0.0_dp
    DEALLOCATE(occ_tmp)
    nstate = nocc + nextra
    IF (ionode) THEN
      WRITE(6, '(A40,I5)') 'Davidson empty bands (nbnd_extra) = ', nextra
      WRITE(6, '(A40,I5)') 'Davidson nstate (occ+empty) = ', nstate
    END IF
  END SUBROUTINE k_davidson_bands

  !==========================================================================
  ! scf_davidson_k
  !--------------------------------------------------------------------------
  ! Purpose: closed-shell SCF with k points. Same loop as scf_davidson:
  !   rebuild V from rho_in, diagonalize, mix rho, adapt ethr. A hybrid
  !   (hfx_scale > 0) builds K_ACE from one e_hfx_k on the occupied columns
  !   before each diagonalization and adds K_ACE in the callback. The printed
  !   energy is a final e_hfx_k on the orbitals that leave the last solve.
  ! Equation: the density is 5.5 and the energy is 5.6. Hybrid exchange is
  !   5.8 and 5.9. The diagonal of the Davidson preconditioner at k is the
  !   Gamma one with |G|^2 replaced by |k+G|^2:
  !   h_diag(m) = 0.5*twopibya2*hgk(m,ik) + vloc0, vloc0 = eigrxvps(1).
  !   Exchange is not in h_diag. ethr and the Pulay mix are unchanged from
  !   scf_davidson, because both act on the one density. There is no
  !   fill_empty_bands (5.11 e): a zero column of orb_k stops the run.
  ! Arguments:
  !   geo_step  intent(in)  geometry step, as scf_davidson. Forces follow
  !                         the final energy (5.10) when the task is geometry.
  ! Parallelisation: every rank holds every k point (D6) and loops over them.
  !   MPI_GROUPS > 1 stops. davidson_solve_k and the energy routines do their
  !   own MPI sums.
  ! Spec section: D4, D5, 5.2, 5.5, 5.6, 5.8, 5.9, 5.10, 5.11 e.
  !==========================================================================
  SUBROUTINE scf_davidson_k(geo_step)
    USE kpoint_types, ONLY: orb_k, hgk, ngk_l, ngkx_l, nkpt
    USE parallel_env, ONLY: ionode, n_cp_grps
    USE run_control, ONLY: scf_converged, dav, read_restart, TASK_OPTION, tfor, task_needs_forces
    USE cell_types, ONLY: g0_stat, g0_ip, hg, ngrho_l, twopibya2, cell_volume
    USE electronic_state, ONLY: etotal, hfx_scale, open_shell, &
         nspin_den, nstate, rho_g, tn_velec
    USE ions_types, ONLY: eigrxvps
    USE mympi, ONLY: MPI_GlobSumR2s, MPI_RBcasts
    USE density, ONLY: rhog2r, rhor2g
    USE density_k, ONLY: eval_density_k
    USE potential, ONLY: eval_pot
    USE xc, ONLY: cal_vpot_ex
    USE total_energy_k, ONLY: e_total_k, pp_energy_k
    USE total_energy, ONLY: e_sr
    USE nuclear_grad, ONLY: local_pp_forces
    USE nuclear_grad_k, ONLY: nl_forces_k
    USE davidson_solver, ONLY: davidson_solve_k, dav_timer_reset, dav_timer_report
    USE apply_h_k_mod, ONLY: apply_H_k_iface, k_apply_ik, k_apply_ispin
    USE hfx_k, ONLY: e_hfx_k
    USE ace_k, ONLY: ace_k_build
    USE density_mix, ONLY: density_mix_reset, density_mix_step
    USE restart_write_mod, ONLY: maxruntime_reached, maxruntime_stop
    USE scf_status, ONLY: scf_report
    USE constants, ONLY: fourpi
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: geo_step
    INTEGER :: nb, nocc, scf, n_hpsi, n_notconv, n_iter
    INTEGER :: n_hpsi_tot, n_iter_tot, nscf_done, n_hpsi_k, n_notconv_k, n_iter_k
    INTEGER :: ik, n, m, nloc, nel, ig0
    REAL(dp) :: ethr, ethr_min, dE_est, e_prev, vloc_avg, t0, t1, wall, nrm, homo, lumo, gap
    REAL(dp), ALLOCATABLE :: kin(:), h_diag(:), eps(:, :)
    COMPLEX(dp), ALLOCATABLE :: rho_in(:), rho_out_g(:), hx(:, :, :)
    LOGICAL :: first_retry, redo, hybrid_run

  CALL tm_start(TM_SCF_DAV_K)   ! timing
    t0 = tm_wtime()
    hybrid_run = hfx_scale > 0.0_dp
    IF (n_cp_grps /= 1) THEN
      IF (ionode) WRITE(6, '(A)') 'scf_davidson_k: MPI_GROUPS > 1 with k points is phase K8'
      STOP
    END IF
    IF (open_shell .OR. nspin_den /= 1) THEN
      IF (ionode) WRITE(6, '(A)') 'scf_davidson_k: Davidson k SCF is closed shell only (D5)'
      STOP
    END IF
    IF (.NOT. ALLOCATED(orb_k)) THEN
      IF (ionode) WRITE(6, '(A)') 'scf_davidson_k: orb_k is not allocated'
      STOP
    END IF

    nb = nstate
    nocc = dav%nocc
    IF (nocc <= 0) nocc = nb
    dav%nocc = nocc

    ! 5.11 e: the guess already filled every column. A zero column is an error.
    DO ik = 1, nkpt
      DO n = 1, nb
        nrm = 0.0_dp
        DO m = 1, ngk_l(ik)
          nrm = nrm + REAL(CONJG(orb_k(m, n, ik)) * orb_k(m, n, ik), dp)
        END DO
        CALL MPI_GlobSumR2s(nrm)
        IF (nrm <= 1.0e-12_dp) THEN
          IF (ionode) WRITE(6, '(A,I0,A,I0,A)') 'scf_davidson_k: column ', n, &
               ' of k point ', ik, ' is zero'
          STOP
        END IF
      END DO
    END DO

    ALLOCATE(kin(ngkx_l), h_diag(ngkx_l), eps(nb, nkpt))
    ALLOCATE(rho_in(ngrho_l), rho_out_g(ngrho_l))
    IF (hybrid_run) ALLOCATE(hx(ngkx_l, nstate, nkpt))
    eps = 0.0_dp

    IF (read_restart) THEN
      ! Continue from the density of the orbitals in the file, as at Gamma.
      CALL eval_density_k
      CALL rhor2g
      ethr = 1.0e-6_dp
    ELSE
      ethr = dav%diago_thr_init
    END IF
    rho_in = rho_g(1:ngrho_l, 1)
    rho_out_g = rho_in
    nel = MAX(1, tn_velec)
    k_apply_ispin = 1

    CALL density_mix_reset(ngrho_l, dav%mix_nhist, dav%mix_alpha, &
         dav%mix_kerker_q0, dav%mix_type)
    CALL dav_timer_reset()
    n_hpsi_tot = 0
    n_iter_tot = 0
    e_prev = 0.0_dp
    ethr_min = 1.0e-13_dp
    first_retry = .TRUE.

    IF (ionode) THEN
      WRITE(6, '(A,I0)') '==== Davidson SCF (k path) geo_step=', geo_step
      WRITE(6, '(A,A)') '  ELECTRONIC_SOLVER = ', TRIM(dav%solver)
      WRITE(6, '(A,I0,A,I0,A,I0,A,I0)') '  nkpt=', nkpt, '  nocc=', nocc, &
           '  nbnd_extra=', nb - nocc, '  nstate=', nb
      WRITE(6, '(A,ES10.2,A,ES10.2)') '  ethr_init=', ethr, '  scf_tol=', dav%scf_tol
      WRITE(6, '(A5,A16,A14,A14,A12,A8,A8,A8)') &
           'SCF', 'E_tot', 'dE', 'dE_est', 'ethr', 'it', 'H|v>', 'nc'
    END IF

    nscf_done = 0
    scf_converged = .FALSE.
    DO scf = 1, dav%scf_max
      nscf_done = scf
      redo = .TRUE.
      DO WHILE (redo)
        redo = .FALSE.
        rho_g(1:ngrho_l, 1) = rho_in
        CALL rhog2r
        CALL eval_pot
        CALL cal_vpot_ex
        CALL pp_energy_k

        IF (g0_stat) THEN
          vloc_avg = REAL(eigrxvps(1), dp)
        ELSE
          vloc_avg = 0.0_dp
        END IF
        CALL MPI_RBcasts(vloc_avg, g0_ip)

        ! One pair loop per outer step. K_ACE is exact on these occupied
        ! columns. The Davidson subspace vectors outside that set see the
        ! low-rank operator. The next outer step rebuilds xi.
        IF (hybrid_run) THEN
          CALL e_hfx_k(hx)
          CALL ace_k_build(hx, nocc)
        END IF

        n_hpsi = 0
        n_notconv = 0
        n_iter = 0
        DO ik = 1, nkpt
          nloc = ngk_l(ik)
          DO m = 1, nloc
            kin(m) = 0.5_dp * twopibya2 * hgk(m, ik)
            h_diag(m) = kin(m) + vloc_avg
          END DO
          k_apply_ik = ik
          IF (hybrid_run) THEN
            CALL davidson_solve_k(nloc, ngkx_l, nb, nocc, orb_k(:, :, ik), eps(:, ik), &
                 h_diag(1:nloc), kin(1:nloc), ethr, dav%ndim, dav%it_max, &
                 TRIM(dav%precond), apply_H_k_ace, n_hpsi_k, n_notconv_k, n_iter_k)
          ELSE
            CALL davidson_solve_k(nloc, ngkx_l, nb, nocc, orb_k(:, :, ik), eps(:, ik), &
                 h_diag(1:nloc), kin(1:nloc), ethr, dav%ndim, dav%it_max, &
                 TRIM(dav%precond), apply_H_k_iface, n_hpsi_k, n_notconv_k, n_iter_k)
          END IF
          n_hpsi = n_hpsi + n_hpsi_k
          n_notconv = n_notconv + n_notconv_k
          n_iter = n_iter + n_iter_k
        END DO
        n_hpsi_tot = n_hpsi_tot + n_hpsi
        n_iter_tot = n_iter_tot + n_iter

        CALL eval_density_k
        CALL rhor2g
        rho_out_g = rho_g(1:ngrho_l, 1)
        CALL pp_energy_k
        CALL e_total_k

        dE_est = k_density_residual(rho_out_g, rho_in, ig0)
        IF (ionode) THEN
          WRITE(6, '(I5,F16.8,2ES14.4,ES12.2,I8,I8,I8)') &
               scf, etotal, etotal - e_prev, dE_est, ethr, n_iter, n_hpsi, n_notconv
        END IF

        IF (scf == 1 .AND. first_retry .AND. dE_est < ethr * REAL(nel, dp)) THEN
          ethr = MAX(0.1_dp * dE_est / REAL(nel, dp), ethr_min)
          first_retry = .FALSE.
          redo = .TRUE.
          IF (ionode) WRITE(6, '(A,ES12.2)') '  re-diagonalize: ethr tightened to ', ethr
        END IF
      END DO

      e_prev = etotal
      scf_converged = dE_est < dav%scf_tol
      ! Checked before leaving a converged SCF, so that a geometry optimization
      ! with short SCF cycles stops too.
      IF (maxruntime_reached(scf)) EXIT
      IF (scf_converged) EXIT

      ethr = MAX(MIN(ethr, 0.1_dp * dE_est / REAL(nel, dp)), ethr_min)
      CALL density_mix_step(rho_in, rho_out_g)
      IF (g0_stat) THEN
        rho_in(1) = CMPLX(REAL(rho_out_g(1), dp), 0.0_dp, KIND=dp)
      END IF
    END DO

    rho_g(1:ngrho_l, 1) = rho_out_g
    CALL rhog2r
    CALL eval_pot
    CALL cal_vpot_ex
    ! One more diagonalization from the converged density. xi is built from
    ! the orbitals that enter it, so K_ACE matches H_x on those columns.
    ! After MAXRUNTIME there is no time for it: E_x stays that of the last step.
    IF (hybrid_run .AND. .NOT. maxruntime_stop) THEN
      CALL e_hfx_k(hx)
      CALL ace_k_build(hx, nocc)
      IF (g0_stat) THEN
        vloc_avg = REAL(eigrxvps(1), dp)
      ELSE
        vloc_avg = 0.0_dp
      END IF
      CALL MPI_RBcasts(vloc_avg, g0_ip)
      n_notconv = 0
      DO ik = 1, nkpt
        nloc = ngk_l(ik)
        DO m = 1, nloc
          kin(m) = 0.5_dp * twopibya2 * hgk(m, ik)
          h_diag(m) = kin(m) + vloc_avg
        END DO
        k_apply_ik = ik
        CALL davidson_solve_k(nloc, ngkx_l, nb, nocc, orb_k(:, :, ik), eps(:, ik), &
             h_diag(1:nloc), kin(1:nloc), ethr, dav%ndim, dav%it_max, &
             TRIM(dav%precond), apply_H_k_ace, n_hpsi_k, n_notconv_k, n_iter_k)
        n_hpsi_tot = n_hpsi_tot + n_hpsi_k
        n_iter_tot = n_iter_tot + n_iter_k
        n_notconv = n_notconv + n_notconv_k
      END DO
      CALL eval_density_k
      CALL rhor2g
      CALL eval_pot
      CALL cal_vpot_ex
      ! Printed E and E_x are the full pair values on the orbitals that
      ! leave this solve. ehfx from the build above belongs to the orbitals
      ! that entered it.
      CALL e_hfx_k(hx)
    END IF
    CALL pp_energy_k
    CALL e_total_k
    ! e_total_k calls e_sr and zeroes force. The force pieces follow that call.
    IF (task_needs_forces() .AND. TASK_OPTION /= 'MOLECULAR_DYNAMICS' .AND. &
         .NOT. maxruntime_stop) THEN
      tfor = .TRUE.
      CALL e_sr
      CALL local_pp_forces
      CALL nl_forces_k
    END IF

    t1 = tm_wtime()
    wall = t1 - t0
    IF (ionode) THEN
      WRITE(6, '(A)') '---- Davidson SCF summary ----'
      WRITE(6, '(A,I0)') '  SCF iterations = ', nscf_done
      WRITE(6, '(A,I0)') '  Total H|v>     = ', n_hpsi_tot
      WRITE(6, '(A,I0)') '  Total Dav its  = ', n_iter_tot
      WRITE(6, '(A,F12.3,A)') '  Wall time      = ', wall, ' s'
      DO ik = 1, nkpt
        WRITE(6, '(A,I0,A)') '  Eigenvalues (Ha), ik=', ik, ':'
        WRITE(6, '(4X,8F12.6)') eps(1:nb, ik)
      END DO
      IF (nb > nocc .AND. nocc >= 1) THEN
        homo = eps(nocc, 1)
        lumo = eps(nocc + 1, 1)
        DO ik = 2, nkpt
          homo = MAX(homo, eps(nocc, ik))
          lumo = MIN(lumo, eps(nocc + 1, ik))
        END DO
        gap = lumo - homo
        WRITE(6, '(A,F12.6,A)') '  highest occupied   = ', homo, ' Ha'
        WRITE(6, '(A,F12.6,A)') '  lowest unoccupied  = ', lumo, ' Ha'
        WRITE(6, '(A,F12.6,A,F12.3,A)') '  fundamental gap    = ', gap, ' Ha (', &
             gap * 27211.386245988_dp, ' meV)'
      END IF
      IF (n_notconv > 0) WRITE(6, '(A,I0)') &
           '  WARNING: unconverged bands at last step = ', n_notconv
      CALL dav_timer_report()
      WRITE(6, '(A)') '==== End Davidson SCF ===='
    END IF
    IF (.NOT. maxruntime_stop) CALL scf_report(scf_converged, nscf_done)

    DEALLOCATE(kin, h_diag, eps, rho_in, rho_out_g)
    IF (ALLOCATED(hx)) DEALLOCATE(hx)

  CALL tm_stop(TM_SCF_DAV_K)   ! timing
  CONTAINS

    ! Same residual as scf_davidson: Omega * sum_{half, G/=0} 4*pi |drho|^2 / |G|^2.
    ! The density is on the half-sphere list, so this does not use hgk.
    REAL(dp) FUNCTION k_density_residual(rout, rin, ig0_out)
      COMPLEX(dp), INTENT(IN) :: rout(:), rin(:)
      INTEGER, INTENT(OUT) :: ig0_out
      INTEGER :: ig
      REAL(dp) :: s, g2
      COMPLEX(dp) :: dr
      s = 0.0_dp
      ig0_out = 1
      IF (g0_stat) ig0_out = 2
      DO ig = ig0_out, ngrho_l
        g2 = twopibya2 * hg(ig)
        IF (g2 < 1.0e-12_dp) CYCLE
        dr = rout(ig) - rin(ig)
        s = s + fourpi * REAL(CONJG(dr) * dr, dp) / g2
      END DO
      CALL MPI_GlobSumR2s(s)
      k_density_residual = cell_volume * s
    END FUNCTION k_density_residual

  END SUBROUTINE scf_davidson_k

  !==========================================================================
  ! apply_H_k_ace
  !--------------------------------------------------------------------------
  ! Purpose: Davidson callback for a closed-shell hybrid. Semilocal H, then
  !   K_ACE on the same vectors. The semilocal path keeps apply_H_k_iface.
  ! Equation: hpsi = (T + V_s + V_NL) psi + K_ACE psi, with K_ACE from 5.9.
  !   The k point and the spin are k_apply_ik and k_apply_ispin.
  ! Arguments: nvec, psi_in(:,:), hpsi_out(:,:) as apply_h_iface.
  !   Both leading dimensions are ngkx_l.
  ! Parallelisation: that of apply_H_k and ace_k_apply_vectors.
  ! Spec section: 5.2, 5.3, 5.4, 5.9.
  !==========================================================================
  SUBROUTINE apply_H_k_ace(nvec, psi_in, hpsi_out)
    USE kpoint_types, ONLY: ngkx_l
    USE apply_h_k_mod, ONLY: apply_H_k, k_apply_ik, k_apply_ispin
    USE ace_k, ONLY: ace_k_apply_vectors
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec
    COMPLEX(dp), INTENT(IN) :: psi_in(:, :)
    COMPLEX(dp), INTENT(OUT) :: hpsi_out(:, :)
    COMPLEX(dp), ALLOCATABLE :: kace(:, :)

    IF (SIZE(psi_in, 1) /= ngkx_l .OR. SIZE(hpsi_out, 1) /= ngkx_l) THEN
      WRITE(6, '(A)') 'apply_H_k_ace: leading dimension is not ngkx_l'
      STOP
    END IF
    CALL apply_H_k(k_apply_ik, k_apply_ispin, nvec, psi_in, hpsi_out)
    ALLOCATE(kace(ngkx_l, nvec))
    CALL ace_k_apply_vectors(k_apply_ik, nvec, psi_in, kace)
    hpsi_out(:, :) = hpsi_out(:, :) + kace(:, :)
    DEALLOCATE(kace)
  END SUBROUTINE apply_H_k_ace

END MODULE scf_davidson_k_mod
