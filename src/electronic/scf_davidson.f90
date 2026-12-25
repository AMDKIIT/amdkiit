! -----------------------------------------------------------------------------
! Phase 5 / Davidson (Spec §6.4–6.6): explicit SCF loop for ELECTRONIC_SOLVER =
! davidson. Sits next to wfn_opt via electronic_step; does not edit the
! minimizer body.
!
! Public
!   scf_davidson
!
! Date: 2026-11-10 (Davidson Phase 5)
! -----------------------------------------------------------------------------
MODULE scf_davidson_mod
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: scf_davidson

CONTAINS

  SUBROUTINE apply_h_scf(nvec, psi_in, hpsi_out)
    USE apply_h_mod, ONLY: apply_H
    INTEGER, INTENT(IN) :: nvec
    COMPLEX(dp), INTENT(IN)  :: psi_in(:,:)
    COMPLEX(dp), INTENT(OUT) :: hpsi_out(:,:)
    CALL apply_H(nvec, psi_in, hpsi_out)
  END SUBROUTINE apply_h_scf

  !==========================================================================
  SUBROUTINE scf_davidson(geo_step)
  !--------------------------------------------------------------------------
  ! Purpose: Spec §6.4 SCF with Pulay mixing and adaptive ethr at Gamma.
  !==========================================================================
    USE parallel_env, ONLY: ionode, n_cp_grps
    USE scf_status, ONLY: scf_report
    USE run_control, ONLY: scf_converged, dav, TASK_OPTION, read_restart, tfor, task_needs_forces
    USE cell_types, ONLY: g0_stat, g0_ip, gamma_point, hg, ngpw_l, ngrho_l, &
         twopibya2, cell_volume
    USE electronic_state, ONLY: orb, nstate, occ, rho, rho_g, V_POT, &
         etotal, tn_velec, open_shell, nspin_den, is_hybrid_func, hfx_scale, use_ace, &
         eke, enl, eloc, exc, estat
    USE ions_types, ONLY: eigrxvps, l_upf, force
    USE mympi, ONLY: MPI_RBcasts, MPI_GlobSumR2s
    USE density, ONLY: eval_density, rhor2g, rhog2r
    USE potential, ONLY: eval_pot
    USE xc, ONLY: cal_vpot_ex
    USE pseudopotential, ONLY: pp_energy
    USE total_energy, ONLY: e_total, e_sr
    USE nuclear_grad, ONLY: local_pp_forces, NLFOR, UPF_NLFOR
    USE davidson_solver, ONLY: davidson_solve_gamma, dav_timer_reset, dav_timer_report
    USE density_mix, ONLY: density_mix_reset, density_mix_step
    USE restart_write_mod, ONLY: maxruntime_reached, maxruntime_stop
    USE constants, ONLY: fourpi
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: geo_step

    INTEGER :: npw, npwx, nb, nocc, scf, n_hpsi, n_notconv, n_iter
    INTEGER :: n_hpsi_tot, n_iter_tot, nscf_done, ig0, nel
    REAL(dp) :: ethr, ethr_min, dE_est, e_prev, vloc_avg, t0, t1, wall
    REAL(dp), ALLOCATABLE :: kin(:), h_diag(:), eps(:)
    COMPLEX(dp), ALLOCATABLE :: rho_in(:), rho_out_g(:), psi(:,:)
    LOGICAL :: first_retry, do_forces, redo
    REAL(dp) :: gap

  CALL tm_start(TM_SCF_DAV)   ! timing
    t0 = tm_wtime()
    CALL scf_guards()

    npw = ngpw_l
    npwx = ngpw_l
    nb = nstate
    nocc = dav%nocc
    IF (nocc <= 0) nocc = COUNT(occ(1:nstate) > 1.0e-8_dp)
    dav%nocc = nocc

    ALLOCATE(kin(npw), h_diag(npw), eps(nb), psi(npwx, nb))
    ALLOCATE(rho_in(ngrho_l), rho_out_g(ngrho_l))

    ! kin(G) = 0.5*|G|^2 in Ha. |G|^2 = twopibya2*hg (Spec §5.4).
    kin = 0.5_dp * twopibya2 * hg(1:npw)
    ! Initial orbitals; fill near-empty extra bands with smooth random starts.
    psi = orb(1:npwx, 1:nb)
    CALL fill_empty_bands(npw, kin, nocc, nb, psi)

    ! rho_in: atomic superposition already in Rho_G, unless restart loaded orbitals.
    IF (read_restart) THEN
      orb(1:npwx, 1:nb) = psi
      CALL eval_density
      CALL rhor2g
      ethr = 1.0e-6_dp          ! Spec §6.4: start from converged orbitals
    ELSE
      ethr = dav%diago_thr_init
    END IF
    rho_in = rho_g(1:ngrho_l, 1)
    nel = MAX(1, tn_velec)

    CALL density_mix_reset(ngrho_l, dav%mix_nhist, dav%mix_alpha, &
         dav%mix_kerker_q0, dav%mix_type)
    CALL dav_timer_reset()
    n_hpsi_tot = 0
    n_iter_tot = 0
    e_prev = 0.0_dp
    ethr_min = 1.0e-13_dp
    first_retry = .TRUE.

    IF (ionode) THEN
      WRITE(6,'(A,I0)') '==== Davidson SCF (Phase 5) geo_step=', geo_step
      WRITE(6,'(A,A)') '  ELECTRONIC_SOLVER = ', TRIM(dav%solver)
      WRITE(6,'(A,I0,A,I0,A,I0)') '  nocc=', nocc, '  nbnd_extra=', nb - nocc, &
           '  nstate=', nb
      WRITE(6,'(A,ES10.2,A,ES10.2)') '  ethr_init=', ethr, '  scf_tol=', dav%scf_tol
      WRITE(6,'(A5,A16,A14,A14,A12,A8,A8,A8)') &
           'SCF', 'E_tot', 'dE', 'dE_est', 'ethr', 'it', 'H|v>', 'nc'
    END IF

    nscf_done = 0
    scf_converged = .FALSE.
    DO scf = 1, dav%scf_max
      nscf_done = scf
      redo = .TRUE.
      DO WHILE (redo)
        redo = .FALSE.
        ! V_KS from rho_in on every diagonalization, including the first SCF
        ! step and a tightened retry. A later geometry step has new structure
        ! factors, so the potential left by initialize is not the current H.
        rho_g(1:ngrho_l, 1) = rho_in
        CALL rhog2r
        CALL eval_pot
        CALL cal_vpot_ex
        CALL pp_energy

        IF (g0_stat) THEN
          vloc_avg = REAL(eigrxvps(1), dp)
        ELSE
          vloc_avg = 0.0_dp
        END IF
        CALL MPI_RBcasts(vloc_avg, g0_ip)
        h_diag = kin + vloc_avg

        orb(1:npwx, 1:nb) = psi
        CALL davidson_solve_gamma(npw, npwx, nb, nocc, psi, eps, h_diag, kin, &
             ethr, dav%ndim, dav%it_max, TRIM(dav%precond), apply_h_scf, &
             n_hpsi, n_notconv, n_iter)
        orb(1:npwx, 1:nb) = psi
        n_hpsi_tot = n_hpsi_tot + n_hpsi
        n_iter_tot = n_iter_tot + n_iter

        CALL eval_density
        CALL rhor2g
        rho_out_g = rho_g(1:ngrho_l, 1)
        CALL pp_energy
        CALL e_total

        dE_est = density_residual_energy(rho_out_g, rho_in)

        IF (ionode) THEN
          WRITE(6,'(I5,F16.8,2ES14.4,ES12.2,I8,I8,I8)') &
               scf, etotal, etotal - e_prev, dE_est, ethr, n_iter, n_hpsi, n_notconv
        END IF

        ! First-step adaptive re-diagonalization (Spec §6.4): same SCF index, no mix.
        IF (scf == 1 .AND. first_retry .AND. dE_est < ethr * REAL(nel, dp)) THEN
          ethr = MAX(0.1_dp * dE_est / REAL(nel, dp), ethr_min)
          first_retry = .FALSE.
          redo = .TRUE.
          IF (ionode) WRITE(6,'(A,ES12.2)') &
               '  re-diagonalize: ethr tightened to ', ethr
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
      ! Keep the electron count from rho_out (Spec §6.4). G=0 lives on one rank.
      IF (g0_stat) THEN
        rho_in(1) = CMPLX(REAL(rho_out_g(1), dp), 0.0_dp, KIND=dp)
      END IF
    END DO

    ! Final energy / forces for eprint and geometry.
    rho_g(1:ngrho_l, 1) = rho_out_g
    CALL rhog2r
    CALL eval_pot
    CALL cal_vpot_ex
    CALL pp_energy
    CALL e_total

    do_forces = (task_needs_forces() .AND. TASK_OPTION /= 'MOLECULAR_DYNAMICS' .AND. &
         .NOT. maxruntime_stop)
    IF (do_forces) THEN
      tfor = .TRUE.
      CALL e_sr
      CALL local_pp_forces
      IF (l_upf) THEN
        CALL upf_NLFOR
      ELSE
        CALL NLFOR
      END IF
    END IF

    t1 = tm_wtime()
    wall = t1 - t0
    IF (ionode) THEN
      WRITE(6,'(A)') '---- Davidson SCF summary ----'
      WRITE(6,'(A,I0)') '  SCF iterations = ', nscf_done
      WRITE(6,'(A,I0)') '  Total H|v>     = ', n_hpsi_tot
      WRITE(6,'(A,I0)') '  Total Dav its  = ', n_iter_tot
      WRITE(6,'(A,F12.3,A)') '  Wall time      = ', wall, ' s'
      WRITE(6,'(A)') '  Eigenvalues (Ha):'
      WRITE(6,'(4X,8F12.6)') eps(1:nb)
      IF (nb > nocc) THEN
        gap = eps(nocc + 1) - eps(nocc)
        WRITE(6,'(A,F12.6,A)') '  HOMO-LUMO gap  = ', gap, ' Ha'
      END IF
      IF (n_notconv > 0) WRITE(6,'(A,I0)') &
           '  WARNING: unconverged bands at last step = ', n_notconv
      CALL dav_timer_report()
      WRITE(6,'(A)') '==== End Davidson SCF ===='
    END IF
    IF (.NOT. maxruntime_stop) CALL scf_report(scf_converged, nscf_done)

    DEALLOCATE(kin, h_diag, eps, psi, rho_in, rho_out_g)

  CALL tm_stop(TM_SCF_DAV)   ! timing
  CONTAINS

    SUBROUTINE scf_guards()
      USE cell_types, ONLY: gamma_point
      IF (is_hybrid_func .OR. hfx_scale > 0.0_dp .OR. use_ace) THEN
        IF (ionode) WRITE(6,'(A)') 'scf_davidson: hybrids not available (Phases 1–5)'
        STOP
      END IF
      IF (n_cp_grps /= 1) THEN
        IF (ionode) WRITE(6,'(A)') 'scf_davidson: requires n_cp_grps = 1'
        STOP
      END IF
      IF (open_shell .OR. nspin_den /= 1) THEN
        IF (ionode) WRITE(6,'(A)') 'scf_davidson: closed-shell only in Phase 5'
        STOP
      END IF
      IF (.NOT. gamma_point) THEN
        IF (ionode) WRITE(6,'(A)') 'scf_davidson: Gamma only (k-points = Phase 6)'
        STOP
      END IF
      IF (TASK_OPTION /= 'WAVEFUNCTION_OPTIMIZATION' .AND. &
          TASK_OPTION /= 'GEOMETRY_OPTIMIZATION' .AND. &
          TASK_OPTION /= 'CELL_OPTIMIZATION') THEN
        IF (ionode) WRITE(6,'(A)') 'scf_davidson: not available for this TASK'
        STOP
      END IF
    END SUBROUTINE scf_guards

    SUBROUTINE fill_empty_bands(npw_l, kin_l, nocc_l, nb_l, C)
      INTEGER, INTENT(IN) :: npw_l, nocc_l, nb_l
      REAL(dp), INTENT(IN) :: kin_l(npw_l)
      COMPLEX(dp), INTENT(INOUT) :: C(npw_l, nb_l)
      INTEGER :: j, ig, s
      REAL(dp) :: nrm, r1, r2
      DO j = nocc_l + 1, nb_l
        nrm = 0.0_dp
        DO ig = 1, npw_l
          nrm = nrm + REAL(CONJG(C(ig, j)) * C(ig, j), dp)
        END DO
        CALL MPI_GlobSumR2s(nrm)
        IF (nrm > 1.0e-12_dp) CYCLE
        s = 1000 + j
        DO ig = 1, npw_l
          s = MOD(1103515245 * s + 12345, 2147483647)
          r1 = REAL(s, dp) / 2147483647.0_dp - 0.5_dp
          s = MOD(1103515245 * s + 12345, 2147483647)
          r2 = REAL(s, dp) / 2147483647.0_dp - 0.5_dp
          C(ig, j) = CMPLX(r1, r2, KIND=dp) / (1.0_dp + kin_l(ig))
        END DO
        IF (g0_stat) C(1, j) = CMPLX(REAL(C(1, j), dp), 0.0_dp, KIND=dp)
      END DO
    END SUBROUTINE fill_empty_bands

    ! dE_est = Omega * sum_{half,G≠0} 4π |Δρ|^2 / |G|^2
    ! (= Spec 2π Ω Σ_full |Δρ|^2/|G|^2 because |ρ(-G)|=|ρ(G)|).
    REAL(dp) FUNCTION density_residual_energy(rout, rin)
      COMPLEX(dp), INTENT(IN) :: rout(:), rin(:)
      INTEGER :: ig
      REAL(dp) :: s, g2
      COMPLEX(dp) :: dr
      s = 0.0_dp
      ig0 = 1
      IF (g0_stat) ig0 = 2
      DO ig = ig0, ngrho_l
        g2 = twopibya2 * hg(ig)
        IF (g2 < 1.0e-12_dp) CYCLE
        dr = rout(ig) - rin(ig)
        s = s + fourpi * REAL(CONJG(dr) * dr, dp) / g2
      END DO
      CALL MPI_GlobSumR2s(s)
      density_residual_energy = cell_volume * s
    END FUNCTION density_residual_energy

  END SUBROUTINE scf_davidson

END MODULE scf_davidson_mod
