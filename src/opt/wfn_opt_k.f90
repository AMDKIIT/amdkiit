! -----------------------------------------------------------------------------
! K3 direct minimizer on the k path.
!
! Purpose
!   k-path counterpart of wfn_opt (opt/do_opt.f90) with its helpers FORCES,
!   eval_GMAX (opt/gradient.f90), hess, PRECON and PCG (electronic/cg.f90).
!   Same algorithm as on Gamma, applied to all k points together.
!   Closed and open shell, semilocal functionals and exact exchange.
!   ACE is per k and per spin (5.9). After the occupied SCF, empty bands
!   are relaxed with the full occupied Fock operator and the band energies
!   are printed (5.14). Geometry and molecular dynamics use the 5.10
!   Hellmann-Feynman force. Exact exchange has no ionic term.
!
! Public routines
!   wfn_opt_k — SCF loop of the preconditioned conjugate-gradient minimizer
!
! Provenance: the Gamma routines this follows are adapted from CPMD (MIT).
!
! Spec sections: D5, 5.5, 5.6, 5.7, 5.8, 5.9, 5.10, 5.13, 5.14, section 8 K3 and K7.
! -----------------------------------------------------------------------------
MODULE wfn_opt_k_mod
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: wfn_opt_k

  ! P_k(m) of 5.13 a, (ngkx_l, nkpt). Padding rows are 0.
  REAL(dp), ALLOCATABLE :: precond_k(:, :)
  ! GGNORM of the previous PCG step (5.13 b).
  REAL(dp) :: ggnorm_prev = 0.0_dp
  ! Fixed step of PCG: DELT_ELEC**2 / EMASS = 5*5/400, as on Gamma.
  REAL(dp), PARAMETER :: pcg_step = 5.0_dp * 5.0_dp / 400.0_dp
  ! CPU time inside e_hfx_k and ace_k_apply during the occupied SCF.
  REAL(dp) :: k7_time_full = 0.0_dp
  REAL(dp) :: k7_time_ace = 0.0_dp

CONTAINS

  !==========================================================================
  ! wfn_opt_k
  !--------------------------------------------------------------------------
  ! Purpose: minimise the Kohn-Sham energy with respect to orb_k.
  ! Equation: per iteration, in the order of wfn_opt:
  !   rho from orb_k (5.5); rho_g, V_POT, XC by the unchanged routines;
  !   eloc, enl (5.6); dorb = -f*(H c - c*lambda) per k and spin block (5.7, 5.13);
  !   total energy (5.6); gmax, gnorm (5.13 c); PCG step (5.13 a, b);
  !   orthonormalisation per k and per spin block (5.7).
  ! Arguments:
  !   geo_step  intent(in)  geometry step, as wfn_opt
  ! Parallelisation: with one CP group every rank holds every k. With k
  !   pools (K8) this group updates only the k it owns; non-owned slices
  !   of orb_k stay zero. gmax, gnorm and GGNORM are reduced on
  !   cp_inter_grp. Plane-wave sums stay inside the called routines.
  ! Spec section: D5, D6, 5.9, 5.10, 5.13, section 8 K3, K7 and K8.
  !==========================================================================
  SUBROUTINE wfn_opt_k(geo_step)
    USE kpoint_types, ONLY: orb_k, dorb_k, dir_prev_k, k_nempty, ngk_l, ngkx_l, nkpt
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: ionode, n_cp_grps
    USE run_control, ONLY: CONVWF, gopt, restart_freq, &
         TASK_OPTION, tfor, wf_opt, write_restart
    USE restart_write_mod, ONLY: maxruntime_reached, maxruntime_stop
    USE scf_status, ONLY: scf_report
    USE total_energy, ONLY: e_sr
    USE nuclear_grad, ONLY: local_pp_forces
    USE nuclear_grad_k, ONLY: nl_forces_k
    USE restart_k, ONLY: restart_write_wf_k
    USE electronic_state, ONLY: ace_refresh_every, etotal, gmax, hfx_scale, &
         open_shell, n_el_down, n_el_up, nspin_den, nstate, status_ace, switch_ace, use_ace
    USE ace_k, ONLY: ace_k_apply, ace_k_valid
    USE hfx_k, ONLY: e_hfx_k
    USE density, ONLY: rhor2g
    USE density_k, ONLY: eval_density_k
    USE potential, ONLY: eval_pot
    USE xc, ONLY: cal_vpot_ex
    USE total_energy_k, ONLY: e_total_k, pp_energy_k
    USE linalg_k, ONLY: k_orthonormalize
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: geo_step
    INTEGER :: i, ik, n_keep, n_owned
    INTEGER :: ace_conv_phase, ace_pcg_step
    REAL(dp) :: etotal_prev, w_start, w_end, ratio
    LOGICAL :: ace_postconv_rebuild, ace_rebuild_step
    COMPLEX(dp), ALLOCATABLE :: hx_force(:, :, :)

  CALL tm_start(TM_WFN_OPT_K)   ! timing
    IF (.NOT. ALLOCATED(orb_k)) THEN
      IF (ionode) WRITE(6, '(A)') ' wfn_opt_k: orb_k is not allocated'
      STOP
    END IF

    ! The guess filled every k. A pool keeps only the k this group owns.
    n_owned = 0
    DO ik = 1, nkpt
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) THEN
          orb_k(:, :, ik) = (0.0_dp, 0.0_dp)
          CYCLE
        END IF
      END IF
      n_owned = n_owned + 1
    END DO
    IF (ionode) THEN
      WRITE(6, '(A,I0,A,I0,A,I0)') 'K8_OWN n_cp_grps=', n_cp_grps, &
           ' owned=', n_owned, ' nkpt=', nkpt
      FLUSH(6)
    END IF

    IF (.NOT. ALLOCATED(dorb_k)) ALLOCATE(dorb_k(ngkx_l, nstate, nkpt))
    IF (.NOT. ALLOCATED(dir_prev_k)) ALLOCATE(dir_prev_k(ngkx_l, nstate, nkpt))
    dorb_k = (0.0_dp, 0.0_dp)
    dir_prev_k = (0.0_dp, 0.0_dp)
    CALL k_hess()

    etotal_prev = 0.0_dp
    ! Forces with k points are phase K4.
    tfor = .FALSE.
    ! Q1(b): ACE_REFRESH 0 rebuilds only at step 1. N > 0 also rebuilds
    ! every N steps and once after convergence, then the search continues.
    ace_conv_phase = 0
    ace_pcg_step = 0
    ace_postconv_rebuild = .FALSE.
    ace_rebuild_step = .FALSE.
    ace_k_valid = .FALSE.
    k7_time_full = 0.0_dp
    k7_time_ace = 0.0_dp
    DO i = 1, wf_opt%max_step
      CALL CPU_TIME(w_start)
      ace_postconv_rebuild = .FALSE.
      ace_rebuild_step = .FALSE.
      CALL eval_density_k
      CALL rhor2g
      CALL eval_pot
      CALL cal_vpot_ex
      gopt = .FALSE.
      CALL pp_energy_k
      IF (use_ace .AND. status_ace) THEN
        switch_ace = .TRUE.
        IF (i == 1) switch_ace = .FALSE.
        ace_postconv_rebuild = .FALSE.
        IF (ace_refresh_every > 0) THEN
          IF (MOD(i - 1, ace_refresh_every) == 0) switch_ace = .FALSE.
          IF (ace_conv_phase == 1) THEN
            switch_ace = .FALSE.
            ace_postconv_rebuild = .TRUE.
            ace_conv_phase = 2
            ace_rebuild_step = .TRUE.
          END IF
        END IF
      END IF
      CALL k_gradient
      CALL e_total_k
      CALL k_eval_gmax
      ! The post-convergence rebuild changes the gradient discontinuously.
      ! PCG would divide by a gradient already at the cutoff, so that step
      ! restarts the search direction. ACE_REFRESH 0 never sets the flag.
      IF (ace_rebuild_step) THEN
        ace_pcg_step = 1
      ELSE IF (ace_pcg_step > 0) THEN
        ace_pcg_step = ace_pcg_step + 1
      END IF
      IF (ace_pcg_step > 0) THEN
        CALL k_pcg(ace_pcg_step)
      ELSE
        CALL k_pcg(i)
      END IF
      DO ik = 1, nkpt
        IF (n_cp_grps > 1) THEN
          IF (.NOT. k_pool_owns(ik)) CYCLE
        END IF
        IF (open_shell .AND. nspin_den == 2) THEN
          IF (n_el_up > 0) CALL k_orthonormalize(ngk_l(ik), ngkx_l, n_el_up, orb_k(:, 1:n_el_up, ik))
          IF (n_el_down > 0) CALL k_orthonormalize(ngk_l(ik), ngkx_l, n_el_down, &
               orb_k(:, n_el_up + 1:n_el_up + n_el_down, ik))
        ELSE
          ! Empty columns are appended (5.14). k_nempty = 0 keeps nstate.
          n_keep = nstate - k_nempty
          CALL k_orthonormalize(ngk_l(ik), ngkx_l, n_keep, orb_k(:, 1:n_keep, ik))
        END IF
      END DO
      ! Same three restart triggers as wfn_opt: store interval, wall time, final.
      IF (TASK_OPTION == 'WAVEFUNCTION_OPTIMIZATION') THEN
        IF (write_restart .AND. restart_freq > 0) THEN
          IF (MOD(i, restart_freq) == 0) CALL restart_write_wf_k()
        END IF
      END IF
      CALL CPU_TIME(w_end)
      IF (TASK_OPTION /= 'MOLECULAR_DYNAMICS') THEN
        IF (maxruntime_reached(i)) EXIT
      END IF

      IF (ionode) THEN
        WRITE(6, '(A,I4,3X,F16.6,6X,F16.6,12X,E16.6,8X,F10.1)') "#", i, etotal, &
             ABS(etotal_prev - etotal), gmax, (w_end - w_start) * 1000
        OPEN(7, FILE="SP_ENERGY.dat", STATUS="unknown", POSITION="APPEND")
        WRITE(7, '(I4,3X,F16.6,8X,F10.1)') i, etotal, (w_end - w_start) * 1000
        CLOSE(7)
      END IF
      etotal_prev = etotal
      IF (CONVWF) THEN
        IF (use_ace .AND. status_ace .AND. ace_refresh_every > 0 .AND. ace_conv_phase == 0) THEN
          ace_conv_phase = 1
          CONVWF = .FALSE.
        ELSE IF (ace_postconv_rebuild) THEN
          CONVWF = .FALSE.
        ELSE
          EXIT
        END IF
      END IF
    END DO

    IF (.NOT. maxruntime_stop) CALL scf_report(CONVWF, MIN(i, wf_opt%max_step))

    IF (use_ace .AND. ionode) THEN
      IF (k7_time_ace > 0.0_dp) THEN
        ratio = k7_time_full / k7_time_ace
      ELSE
        ratio = 0.0_dp
      END IF
      WRITE(6, '(A,ES16.8,A,ES16.8,A,ES16.8)') 'K7_SPEED full=', k7_time_full, &
           ' ace=', k7_time_ace, ' ratio=', ratio
      FLUSH(6)
    END IF

    IF ((TASK_OPTION == 'GEOMETRY_OPTIMIZATION' .AND. .NOT. maxruntime_stop) .OR. &
         TASK_OPTION == 'MOLECULAR_DYNAMICS') THEN
      CALL eval_density_k
      CALL rhor2g
      CALL eval_pot
      CALL cal_vpot_ex
      CALL pp_energy_k
      ! The last PCG step updates orb_k after ehfx was set. The density
      ! above is the final orbitals. Refresh ehfx so the printed energy
      ! is the hybrid energy of those orbitals. The force below is 5.10
      ! (Ewald, local including NLCC, nonlocal). Exact exchange has no
      ! ionic term, so this array is discarded.
      IF (hfx_scale > 0.0_dp) THEN
        ALLOCATE(hx_force(ngkx_l, nstate, nkpt))
        IF (use_ace .AND. status_ace .AND. ace_k_valid) THEN
          CALL ace_k_apply(hx_force)
        ELSE
          CALL e_hfx_k(hx_force)
        END IF
        DEALLOCATE(hx_force)
      END IF
      CALL e_total_k
      tfor = .TRUE.
      CALL e_sr
      CALL local_pp_forces
      CALL nl_forces_k
    END IF

    ! 5.14. Occupied orbitals are already converged. Empty bands are relaxed
    ! at this potential and the band energies are printed. The final
    ! wavefunction restart is written after that, so it stores the empty bands.
    ! After MAXRUNTIME the restart is written at once: relaxing the empty bands
    ! can take longer than the whole minimization.
    IF (maxruntime_stop) THEN
      IF (ionode) WRITE(6, '(A)') 'Band energies are skipped (MAXRUNTIME).'
    ELSE
  CALL tm_start(TM_K_BAND_ENERGIES)   ! timing
      CALL k_print_band_energies()
  CALL tm_stop(TM_K_BAND_ENERGIES)   ! timing
    END IF
    IF (TASK_OPTION == 'WAVEFUNCTION_OPTIMIZATION') THEN
      IF (write_restart) CALL restart_write_wf_k()
    END IF
  CALL tm_stop(TM_WFN_OPT_K)   ! timing
  END SUBROUTINE wfn_opt_k

  !==========================================================================
  ! k_gradient
  !--------------------------------------------------------------------------
  ! Purpose: electronic gradient of every k point. k counterpart of
  !   apply_H + scale_hpsi_to_grad + FORCES.
  ! Equation (5.7, 5.8, 5.13): lambda = C^H (H C) per k and per spin block,
  !   H = H_semilocal + H_x when hfx_scale > 0. H_x is added before k_lagrange.
  !   C2_nk = -f_n * (H c_nk - sum_j c_jk * lambda_jn).
  !   Open shell uses V_POT(:,1) on columns 1:n_el_up and V_POT(:,2) on the
  !   rest. The cross-spin block of lambda stays zero. Closed shell is one
  !   block and calls apply_H_k with ispin = 1.
  !   As on Gamma, f_n = 1 is used for an unoccupied column, and rows and
  !   columns of lambda that belong to unoccupied states are set to 0.
  !   The gradient is not multiplied by the k weight.
  !   With ACE in scope, a rebuild step still adds the full H_x. Later
  !   steps add K_ACE (5.9). The -f scale below is unchanged.
  ! Arguments: none. Reads orb_k and V_POT. Writes dorb_k.
  ! Parallelisation: apply_H_k and k_lagrange hold the MPI sums.
  ! Spec section: 5.7, 5.8, 5.9, 5.13.
  !==========================================================================
  SUBROUTINE k_gradient()
    USE kpoint_types, ONLY: orb_k, dorb_k, k_nempty, ngk_l, ngkx_l, nkpt
    USE electronic_state, ONLY: hfx_scale, open_shell, n_el_down, n_el_up, nspin_den, nstate, &
         occ, status_ace, switch_ace, use_ace
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: debug, n_cp_grps
    USE apply_h_k_mod, ONLY: apply_H_k
    USE hfx_k, ONLY: e_hfx_k
    USE ace_k, ONLY: ace_k_apply, ace_k_build, ace_k_diagnostic, ace_k_valid
    USE linalg_k, ONLY: k_lagrange
    IMPLICIT NONE
    INTEGER :: ik, n, j, nloc, ib, i1, nblk, ispin, n_keep
    REAL(dp) :: fn, t0, t1
    COMPLEX(dp), ALLOCATABLE :: hc(:, :), lambda(:, :), hx(:, :, :)

  CALL tm_start(TM_K_GRADIENT)   ! timing
    IF (hfx_scale > 0.0_dp) THEN
      ALLOCATE(hx(ngkx_l, nstate, nkpt))
      IF (use_ace .AND. status_ace .AND. switch_ace .AND. ace_k_valid) THEN
        CALL CPU_TIME(t0)
        CALL ace_k_apply(hx)
        CALL CPU_TIME(t1)
        k7_time_ace = k7_time_ace + (t1 - t0)
      ELSE
        CALL CPU_TIME(t0)
        CALL e_hfx_k(hx)
        CALL CPU_TIME(t1)
        k7_time_full = k7_time_full + (t1 - t0)
        IF (use_ace .AND. status_ace) THEN
          CALL ace_k_build(hx)
          IF (debug) CALL ace_k_diagnostic(hx)
        END IF
      END IF
    END IF

    IF (open_shell .AND. nspin_den == 2) THEN
      DO ik = 1, nkpt
        IF (n_cp_grps > 1) THEN
          IF (.NOT. k_pool_owns(ik)) CYCLE
        END IF
        nloc = ngk_l(ik)
        dorb_k(:, :, ik) = (0.0_dp, 0.0_dp)
        DO ib = 1, 2
          IF (ib == 1) THEN
            i1 = 1
            nblk = n_el_up
            ispin = 1
          ELSE
            i1 = n_el_up + 1
            nblk = n_el_down
            ispin = 2
          END IF
          IF (nblk < 1) CYCLE
          ALLOCATE(hc(ngkx_l, nblk), lambda(nblk, nblk))
          CALL apply_H_k(ik, ispin, nblk, orb_k(:, i1:i1 + nblk - 1, ik), hc)
          IF (hfx_scale > 0.0_dp) hc(:, :) = hc(:, :) + hx(:, i1:i1 + nblk - 1, ik)
          CALL k_lagrange(nloc, ngkx_l, nblk, orb_k(:, i1:i1 + nblk - 1, ik), hc, lambda)
          DO n = 1, nblk
            DO j = 1, nblk
              IF (occ(i1 + j - 1) == 0.0_dp .OR. occ(i1 + n - 1) == 0.0_dp) &
                   lambda(j, n) = (0.0_dp, 0.0_dp)
            END DO
          END DO
          IF (nloc > 0) THEN
            CALL ZGEMM('N', 'N', nloc, nblk, nblk, (-1.0_dp, 0.0_dp), orb_k(1, i1, ik), ngkx_l, &
                 lambda, nblk, (1.0_dp, 0.0_dp), hc, ngkx_l)
          END IF
          DO n = 1, nblk
            fn = occ(i1 + n - 1)
            IF (fn < 1.0e-5_dp) fn = 1.0_dp
            dorb_k(1:nloc, i1 + n - 1, ik) = -fn * hc(1:nloc, n)
          END DO
          DEALLOCATE(hc, lambda)
        END DO
      END DO
    ELSE
      ! Occupied columns only. Appended empty bands are not in this gradient.
      n_keep = nstate - k_nempty
      ALLOCATE(hc(ngkx_l, n_keep), lambda(n_keep, n_keep))
      DO ik = 1, nkpt
        IF (n_cp_grps > 1) THEN
          IF (.NOT. k_pool_owns(ik)) CYCLE
        END IF
        nloc = ngk_l(ik)
        CALL apply_H_k(ik, 1, n_keep, orb_k(:, 1:n_keep, ik), hc)
        IF (hfx_scale > 0.0_dp) hc(:, :) = hc(:, :) + hx(:, 1:n_keep, ik)
        CALL k_lagrange(nloc, ngkx_l, n_keep, orb_k(:, 1:n_keep, ik), hc, lambda)
        DO n = 1, n_keep
          DO j = 1, n_keep
            IF (occ(j) == 0.0_dp .OR. occ(n) == 0.0_dp) lambda(j, n) = (0.0_dp, 0.0_dp)
          END DO
        END DO
        IF (nloc > 0) THEN
          CALL ZGEMM('N', 'N', nloc, n_keep, n_keep, (-1.0_dp, 0.0_dp), orb_k(1, 1, ik), ngkx_l, &
               lambda, n_keep, (1.0_dp, 0.0_dp), hc, ngkx_l)
        END IF
        dorb_k(:, :, ik) = (0.0_dp, 0.0_dp)
        DO n = 1, n_keep
          fn = occ(n)
          IF (fn < 1.0e-5_dp) fn = 1.0_dp
          dorb_k(1:nloc, n, ik) = -fn * hc(1:nloc, n)
        END DO
      END DO
      DEALLOCATE(hc, lambda)
    END IF
    IF (ALLOCATED(hx)) DEALLOCATE(hx)
  CALL tm_stop(TM_K_GRADIENT)   ! timing
  END SUBROUTINE k_gradient

  !==========================================================================
  ! k_eval_gmax
  !--------------------------------------------------------------------------
  ! Purpose: convergence measures of the gradient. k counterpart of eval_GMAX.
  ! Equation (5.13 c):
  !   gmax = max over k, occupied n, m of |C2_nk(m)|
  !   gnorm = sqrt( sum_k w_k sum_{n occ} <C2_nk|C2_nk>_k
  !                 / (nocc * sum_k w_k*(ngk(ik)+1)/2) )
  !   CONVWF is set by CHK_CNVGRAD with the Gamma threshold.
  ! Arguments: none. Reads dorb_k. Writes gmax, gnorm, CONVWF.
  ! Parallelisation: local maximum and sum, then MPI maximum and MPI sum
  !   on the CP group. With k pools, gmax and gnorm are then reduced on
  !   cp_inter_grp. The denominator uses every k on every rank.
  ! Spec section: 5.13 c, D6, K8.
  !==========================================================================
  SUBROUTINE k_eval_gmax()
    USE kpoint_types, ONLY: dorb_k, ngk, ngk_l, nkpt, wk
    USE electronic_state, ONLY: gnorm, gmax, nstate, occ
    USE run_control, ONLY: CONVWF
    USE gradient, ONLY: CHK_CNVGRAD
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: cp_inter_grp, n_cp_grps
    USE mympi, ONLY: MPI_GlobMaxR2s, MPI_GlobSumR2s
    IMPLICIT NONE
    INTEGER :: ik, n, m, nocc
    REAL(dp) :: val, sum_k, denom

    nocc = 0
    DO n = 1, nstate
      IF (occ(n) > 1.0e-5_dp) nocc = nocc + 1
    END DO
    gmax = 0.0_dp
    gnorm = 0.0_dp
    denom = 0.0_dp
    DO ik = 1, nkpt
      denom = denom + wk(ik) * 0.5_dp * (REAL(ngk(ik), dp) + 1.0_dp)
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) CYCLE
      END IF
      sum_k = 0.0_dp
      DO n = 1, nocc
        DO m = 1, ngk_l(ik)
          val = REAL(CONJG(dorb_k(m, n, ik)) * dorb_k(m, n, ik), dp)
          sum_k = sum_k + val
          gmax = MAX(gmax, SQRT(val))
        END DO
      END DO
      gnorm = gnorm + wk(ik) * sum_k
    END DO
    CALL MPI_GlobSumR2s(gnorm)
    CALL MPI_GlobMaxR2s(gmax)
    IF (n_cp_grps > 1) THEN
      CALL MPI_GlobSumR2s(gnorm, cp_inter_grp)
      CALL MPI_GlobMaxR2s(gmax, cp_inter_grp)
    END IF
    CALL CHK_CNVGRAD(CONVWF, gmax)
    gnorm = SQRT(gnorm / (REAL(nocc, dp) * denom))
  END SUBROUTINE k_eval_gmax

  !==========================================================================
  ! k_hess
  !--------------------------------------------------------------------------
  ! Purpose: diagonal preconditioner of every k point. k counterpart of hess.
  ! Equation (5.13 a):
  !   P_k(m) = 1 / max( HCUT, 0.5*twopibya2*hgk(m,ik) + vloc0
  !            + sum_is sum_iv atom_p_sp(is)*D(iv,is)*beta_g_k(m,iv,is,ik)**2 )
  !   vloc0 = eigrxvps(1), the G = 0 local term, taken from the rank that
  !   owns G = 0. D = wsg (KB) or the diagonal of hlsg (UPF), as in hess.
  ! Arguments: none. Writes precond_k.
  ! Parallelisation: local; vloc0 is broadcast from the G = 0 rank.
  ! Spec section: 5.13 a. Built once per call of wfn_opt_k (fixed cell).
  !==========================================================================
  SUBROUTINE k_hess()
    USE kpoint_types, ONLY: hgk, ngk_l, ngkx_l, nkpt, beta_g_k
    USE cell_types, ONLY: g0_ip, g0_stat, twopibya2
    USE constants, ONLY: hcut
    USE ions_types, ONLY: atom_p_sp, eigrxvps, hlsg, l_upf, lfval, ngh, sp_t, upf_ngh, &
         upf_nghtol, wsg
    USE mympi, ONLY: MPI_RBcasts
    IMPLICIT NONE
    INTEGER :: ik, m, is, iv
    REAL(dp) :: vloc0, vpp

    IF (.NOT. ALLOCATED(beta_g_k)) THEN
      WRITE(6, '(A)') 'k_hess: beta_g_k is not allocated'
      STOP
    END IF
    IF (g0_stat) THEN
      vloc0 = REAL(eigrxvps(1), dp)
    ELSE
      vloc0 = 0.0_dp
    END IF
    CALL MPI_RBcasts(vloc0, g0_ip)

    IF (ALLOCATED(precond_k)) DEALLOCATE(precond_k)
    ALLOCATE(precond_k(ngkx_l, nkpt))
    precond_k = 0.0_dp
    DO ik = 1, nkpt
      DO m = 1, ngk_l(ik)
        vpp = vloc0
        DO is = 1, sp_t
          IF (l_upf) THEN
            DO iv = 1, upf_ngh(is)
              vpp = vpp + atom_p_sp(is) * hlsg(lfval(iv, is), lfval(iv, is), upf_nghtol(iv, is) + 1, is) &
                   * beta_g_k(m, iv, is, ik) * beta_g_k(m, iv, is, ik)
            END DO
          ELSE
            DO iv = 1, ngh(is)
              vpp = vpp + atom_p_sp(is) * wsg(is, iv) * beta_g_k(m, iv, is, ik) * beta_g_k(m, iv, is, ik)
            END DO
          END IF
        END DO
        vpp = 0.5_dp * twopibya2 * hgk(m, ik) + vpp
        IF (vpp < hcut) vpp = hcut
        precond_k(m, ik) = 1.0_dp / vpp
      END DO
    END DO
  END SUBROUTINE k_hess

  !==========================================================================
  ! k_pcg
  !--------------------------------------------------------------------------
  ! Purpose: one preconditioned conjugate-gradient step for all k points.
  !   k counterpart of PRECON + PCG.
  ! Equation (5.13 a, b):
  !   dorb,nk(m) = (1/f_n) * P_k(m) * C2_nk(m)   (f_n > 0.01, else factor 1)
  !   GGNORM    = sum_k w_k sum_{n occ} <dorb,nk|dorb,nk>_k
  !   step 1:   d = dorb
  !   later:    gamma = forget * GGNORM / GGNORM(previous step),
  !             forget = 0.60 (steps <= 10), 0.91 (<= 20), 0.95 (after),
  !             d = dorb + gamma * d(previous)
  !   c = c + (25/400) * d
  !   The preconditioned gradient overwrites dorb_k; d is kept in dir_prev_k.
  ! Arguments:
  !   istep  intent(in)  SCF step, 1 restarts the search direction
  ! Parallelisation: local updates of owned k. GGNORM is an MPI sum on
  !   the CP group, then on cp_inter_grp when k are pooled.
  ! Spec section: 5.13 a, b, D6, K8.
  !==========================================================================
  SUBROUTINE k_pcg(istep)
    USE kpoint_types, ONLY: orb_k, dorb_k, dir_prev_k, k_nempty, ngk_l, nkpt, wk
    USE electronic_state, ONLY: open_shell, n_el_down, n_el_up, nspin_den, nstate, occ
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: cp_inter_grp, n_cp_grps
    USE mympi, ONLY: MPI_GlobSumR2s
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: istep
    INTEGER :: ik, n, m, nocc, nloc, n_keep
    REAL(dp) :: fi, ggnorm, sum_k, cg_gamma, forget

  CALL tm_start(TM_K_PCG)   ! timing
    nocc = 0
    DO n = 1, nstate
      IF (occ(n) > 1.0e-5_dp) nocc = nocc + 1
    END DO

    IF (open_shell .AND. nspin_den == 2) THEN
      n_keep = n_el_up + n_el_down
    ELSE
      n_keep = nstate - k_nempty
    END IF

    ggnorm = 0.0_dp
    DO ik = 1, nkpt
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) CYCLE
      END IF
      nloc = ngk_l(ik)
      DO n = 1, n_keep
        IF (occ(n) > 0.01_dp) THEN
          fi = 1.0_dp / occ(n)
        ELSE
          fi = 1.0_dp
        END IF
        DO m = 1, nloc
          dorb_k(m, n, ik) = fi * precond_k(m, ik) * dorb_k(m, n, ik)
        END DO
      END DO
      sum_k = 0.0_dp
      DO n = 1, nocc
        DO m = 1, nloc
          sum_k = sum_k + REAL(CONJG(dorb_k(m, n, ik)) * dorb_k(m, n, ik), dp)
        END DO
      END DO
      ggnorm = ggnorm + wk(ik) * sum_k
    END DO
    CALL MPI_GlobSumR2s(ggnorm)
    IF (n_cp_grps > 1) CALL MPI_GlobSumR2s(ggnorm, cp_inter_grp)

    IF (istep == 1) THEN
      cg_gamma = 0.0_dp
    ELSE
      IF (istep <= 10) THEN
        forget = 0.60_dp
      ELSE IF (istep <= 20) THEN
        forget = 0.91_dp
      ELSE
        forget = 0.95_dp
      END IF
      cg_gamma = forget * ggnorm / ggnorm_prev
    END IF
    ggnorm_prev = ggnorm

    DO ik = 1, nkpt
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) CYCLE
      END IF
      nloc = ngk_l(ik)
      DO n = 1, n_keep
        DO m = 1, nloc
          dir_prev_k(m, n, ik) = dorb_k(m, n, ik) + cg_gamma * dir_prev_k(m, n, ik)
          orb_k(m, n, ik) = orb_k(m, n, ik) + pcg_step * dir_prev_k(m, n, ik)
        END DO
      END DO
    END DO
  CALL tm_stop(TM_K_PCG)   ! timing
  END SUBROUTINE k_pcg

  !==========================================================================
  ! k_print_band_energies
  !--------------------------------------------------------------------------
  ! Purpose: relax the empty bands at the converged potential and print the
  !   Kohn-Sham eigenvalues.
  ! Equation (5.14): empty bands stay in the orthogonal complement of the
  !   occupied orbitals of the same spin. Their residual is
  !   (1 - P_occ - P_empty) H C_empty, with H = T + V_s + V_NL + H_x.
  !   The correction is P_k times that residual. The step starts at 1 and is
  !   halved when the largest element grows. Stop at GRAD_CUTOFF, when the
  !   step falls below 0.05, or after 80 iterations.
  !   Band energies are the eigenvalues of C^H H C in the occupied-plus-empty
  !   subspace of each spin. The fundamental gap is the lowest empty
  !   eigenvalue minus the highest occupied eigenvalue.
  ! Arguments: none. Reads orb_k and V_POT. Writes the empty columns of orb_k.
  ! Parallelisation: H and the overlaps are summed inside the called routines.
  !   ZHEEV runs on rank 1 and the eigenvalues and eigenvectors are broadcast.
  ! Spec section: 5.14, 5.7, 5.8.
  !==========================================================================
  SUBROUTINE k_print_band_energies()
    USE kpoint_types, ONLY: orb_k, k_nempty, ngk_l, ngkx_l, nkpt
    USE electronic_state, ONLY: hfx_scale, open_shell, nspin_den, nstate
    USE density, ONLY: rhor2g
    USE density_k, ONLY: eval_density_k
    USE potential, ONLY: eval_pot
    USE xc, ONLY: cal_vpot_ex
    USE apply_h_k_mod, ONLY: apply_H_k
    USE hfx_k, ONLY: e_hfx_k, hfx_apply_empty
    USE linalg_k, ONLY: k_lagrange, k_orthonormalize, k_overlap
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: cp_inter_grp, ionode, n_cp_grps
    USE mympi, ONLY: MPI_GlobMaxR2s, MPI_GlobSumC2
    USE run_control, ONLY: wf_opt
    IMPLICIT NONE
    INTEGER, PARAMETER :: empty_it_max = 80
    ! CODATA 2018: 1 Hartree = 27.211386245988 eV.
    REAL(dp), PARAMETER :: ha_to_mev = 27.211386245988_dp * 1000.0_dp
    INTEGER :: ik, ispin, nspin, it, nloc, n_occ, n_empty, i_occ, i_empty
    INTEGER :: ntot, j, m, info, n_done
    REAL(dp) :: gmax, gemax_prev, alpha, homo, lumo, homo_k, lumo_k, direct, gap
    LOGICAL :: any_occ, any_empty
    COMPLEX(dp), ALLOCATABLE :: hx(:, :, :), hxe(:, :, :), hc(:, :), ovl(:, :)
    COMPLEX(dp), ALLOCATABLE :: lam(:, :), y(:, :), psi(:, :), hpsi(:, :), cwork(:, :)
    COMPLEX(dp), ALLOCATABLE :: c_save(:, :, :)
    REAL(dp), ALLOCATABLE :: eps(:)

    ! Final occupied density, so the bands use the orbitals the SCF left.
    CALL eval_density_k
    CALL rhor2g
    CALL eval_pot
    CALL cal_vpot_ex

    nspin = 1
    IF (open_shell .AND. nspin_den == 2) nspin = 2
    n_done = 0
    IF (k_nempty > 0) THEN
      alpha = 1.0_dp
      gemax_prev = HUGE(gemax_prev)
      DO it = 1, empty_it_max
        gmax = 0.0_dp
        IF (hfx_scale > 0.0_dp) THEN
          ALLOCATE(hxe(ngkx_l, nstate, nkpt))
          CALL hfx_apply_empty(hxe)
        END IF
        DO ispin = 1, nspin
          CALL k_band_range(ispin, i_occ, n_occ, i_empty, n_empty)
          IF (n_empty < 1) CYCLE
          ALLOCATE(hc(ngkx_l, n_empty), cwork(ngkx_l, n_empty))
          ALLOCATE(lam(n_empty, n_empty), y(n_empty, n_empty), eps(n_empty))
          IF (n_occ > 0) ALLOCATE(ovl(n_occ, n_empty))
          DO ik = 1, nkpt
            IF (n_cp_grps > 1) THEN
              IF (.NOT. k_pool_owns(ik)) CYCLE
            END IF
            nloc = ngk_l(ik)
            ! H C, then remove the occupied component. H is linear, so
            ! rotating C and H C by the same Y keeps H(C Y) = (H C) Y.
            CALL apply_H_k(ik, ispin, n_empty, orb_k(:, i_empty:i_empty + n_empty - 1, ik), hc)
            IF (hfx_scale > 0.0_dp) hc(:, :) = hc(:, :) + hxe(:, i_empty:i_empty + n_empty - 1, ik)
            IF (n_occ > 0) THEN
              CALL k_overlap(nloc, ngkx_l, n_occ, orb_k(:, i_occ:i_occ + n_occ - 1, ik), &
                   n_empty, hc, ovl, n_occ)
              IF (nloc > 0) THEN
                CALL ZGEMM('N', 'N', nloc, n_empty, n_occ, (-1.0_dp, 0.0_dp), &
                     orb_k(1, i_occ, ik), ngkx_l, ovl, n_occ, (1.0_dp, 0.0_dp), hc, ngkx_l)
              END IF
            END IF
            CALL k_lagrange(nloc, ngkx_l, n_empty, orb_k(:, i_empty:i_empty + n_empty - 1, ik), &
                 hc, lam)
            CALL k_eigh(n_empty, lam, eps, y, info)
            IF (info /= 0) THEN
              IF (ionode) WRITE(6, '(A,I0)') 'k_print_band_energies: ZHEEV info=', info
              STOP
            END IF
            IF (nloc > 0) THEN
              CALL ZGEMM('N', 'N', nloc, n_empty, n_empty, (1.0_dp, 0.0_dp), &
                   hc, ngkx_l, y, n_empty, (0.0_dp, 0.0_dp), cwork, ngkx_l)
              hc(:, :) = cwork(:, :)
              CALL ZGEMM('N', 'N', nloc, n_empty, n_empty, (1.0_dp, 0.0_dp), &
                   orb_k(1, i_empty, ik), ngkx_l, y, n_empty, (0.0_dp, 0.0_dp), cwork, ngkx_l)
              ! Residual of the Ritz vectors, then a preconditioned step.
              DO j = 1, n_empty
                DO m = 1, nloc
                  hc(m, j) = hc(m, j) - eps(j) * cwork(m, j)
                  gmax = MAX(gmax, ABS(hc(m, j)))
                  cwork(m, j) = cwork(m, j) - alpha * precond_k(m, ik) * hc(m, j)
                END DO
              END DO
              orb_k(1:nloc, i_empty:i_empty + n_empty - 1, ik) = cwork(1:nloc, :)
            END IF
            IF (n_occ > 0) THEN
              CALL k_overlap(nloc, ngkx_l, n_occ, orb_k(:, i_occ:i_occ + n_occ - 1, ik), &
                   n_empty, orb_k(:, i_empty:i_empty + n_empty - 1, ik), ovl, n_occ)
              IF (nloc > 0) THEN
                CALL ZGEMM('N', 'N', nloc, n_empty, n_occ, (-1.0_dp, 0.0_dp), &
                     orb_k(1, i_occ, ik), ngkx_l, ovl, n_occ, (1.0_dp, 0.0_dp), &
                     orb_k(1, i_empty, ik), ngkx_l)
              END IF
            END IF
            CALL k_orthonormalize(nloc, ngkx_l, n_empty, orb_k(:, i_empty:i_empty + n_empty - 1, ik))
          END DO
          IF (ALLOCATED(ovl)) DEALLOCATE(ovl)
          DEALLOCATE(hc, cwork, lam, y, eps)
        END DO
        IF (ALLOCATED(hxe)) DEALLOCATE(hxe)
        CALL MPI_GlobMaxR2s(gmax)
        IF (n_cp_grps > 1) CALL MPI_GlobMaxR2s(gmax, cp_inter_grp)
        n_done = it
        IF (gmax > gemax_prev) THEN
          ! A longer step increased the largest residual element. Shorten it.
          ! Below 0.05 the search has stalled, so keep this subspace.
          IF (alpha < 0.05_dp) EXIT
          alpha = 0.5_dp * alpha
        END IF
        gemax_prev = gmax
        IF (gmax < wf_opt%g_cutoff) EXIT
      END DO
      IF (ionode) WRITE(6, '(A,I0,A,ES12.4)') 'Empty-band iterations = ', n_done, &
           '  gmax = ', gmax
    END IF

    IF (hfx_scale > 0.0_dp) THEN
      ALLOCATE(hx(ngkx_l, nstate, nkpt))
      CALL e_hfx_k(hx)
      IF (k_nempty > 0) THEN
        ALLOCATE(hxe(ngkx_l, nstate, nkpt))
        CALL hfx_apply_empty(hxe)
        DO ispin = 1, nspin
          CALL k_band_range(ispin, i_occ, n_occ, i_empty, n_empty)
          IF (n_empty > 0) hx(:, i_empty:i_empty + n_empty - 1, :) = hxe(:, i_empty:i_empty + n_empty - 1, :)
        END DO
        DEALLOCATE(hxe)
      END IF
    END IF

    homo = -HUGE(homo)
    lumo = HUGE(lumo)
    direct = HUGE(direct)
    any_occ = .FALSE.
    any_empty = .FALSE.
    IF (ionode) THEN
      WRITE(6, '(A)') '---- Band energies (Ha) ----'
      WRITE(6, '(A,I0)') '  empty bands per spin = ', k_nempty
    END IF
    ! e_hfx_k gathered into its own temporary. The print needs every k on
    ! this rank's G rows, then the partial orb_k is put back.
    IF (n_cp_grps > 1) THEN
      ALLOCATE(c_save(ngkx_l, nstate, nkpt))
      c_save = orb_k
      CALL MPI_GlobSumC2(orb_k, ngkx_l * nstate * nkpt, cp_inter_grp)
    END IF
    DO ik = 1, nkpt
      homo_k = -HUGE(homo_k)
      lumo_k = HUGE(lumo_k)
      nloc = ngk_l(ik)
      DO ispin = 1, nspin
        CALL k_band_range(ispin, i_occ, n_occ, i_empty, n_empty)
        ntot = n_occ + n_empty
        IF (ntot < 1) CYCLE
        ALLOCATE(psi(ngkx_l, ntot), hpsi(ngkx_l, ntot), lam(ntot, ntot), y(ntot, ntot), eps(ntot))
        IF (n_occ > 0) psi(:, 1:n_occ) = orb_k(:, i_occ:i_occ + n_occ - 1, ik)
        IF (n_empty > 0) psi(:, n_occ + 1:ntot) = orb_k(:, i_empty:i_empty + n_empty - 1, ik)
        CALL apply_H_k(ik, ispin, ntot, psi, hpsi)
        IF (hfx_scale > 0.0_dp) THEN
          IF (n_occ > 0) hpsi(:, 1:n_occ) = hpsi(:, 1:n_occ) + hx(:, i_occ:i_occ + n_occ - 1, ik)
          IF (n_empty > 0) hpsi(:, n_occ + 1:ntot) = hpsi(:, n_occ + 1:ntot) + &
               hx(:, i_empty:i_empty + n_empty - 1, ik)
        END IF
        CALL k_lagrange(nloc, ngkx_l, ntot, psi, hpsi, lam)
        CALL k_eigh(ntot, lam, eps, y, info)
        IF (info /= 0) THEN
          IF (ionode) WRITE(6, '(A,I0)') 'k_print_band_energies: ZHEEV info=', info
          STOP
        END IF
        IF (ionode) THEN
          IF (nspin == 1) THEN
            WRITE(6, '(A,I0)') '  ik=', ik
          ELSE
            WRITE(6, '(A,I0,A,I0)') '  ik=', ik, ' spin=', ispin
          END IF
          WRITE(6, '(4X,8F12.6)') eps(1:ntot)
        END IF
        IF (n_occ > 0) THEN
          any_occ = .TRUE.
          homo = MAX(homo, eps(n_occ))
          homo_k = MAX(homo_k, eps(n_occ))
        END IF
        IF (n_empty > 0) THEN
          any_empty = .TRUE.
          lumo = MIN(lumo, eps(n_occ + 1))
          lumo_k = MIN(lumo_k, eps(n_occ + 1))
        END IF
        DEALLOCATE(psi, hpsi, lam, y, eps)
      END DO
      IF (any_occ .AND. any_empty) direct = MIN(direct, lumo_k - homo_k)
    END DO
    IF (n_cp_grps > 1) THEN
      orb_k = c_save
      DEALLOCATE(c_save)
    END IF
    IF (ionode) THEN
      IF (any_occ) WRITE(6, '(A,F12.6,A)') '  highest occupied   = ', homo, ' Ha'
      IF (any_empty) WRITE(6, '(A,F12.6,A)') '  lowest unoccupied  = ', lumo, ' Ha'
      IF (any_occ .AND. any_empty) THEN
        gap = lumo - homo
        WRITE(6, '(A,F12.6,A,F12.3,A)') '  fundamental gap    = ', gap, ' Ha (', gap * ha_to_mev, ' meV)'
        WRITE(6, '(A,F12.6,A)') '  smallest direct gap = ', direct, ' Ha'
      END IF
      WRITE(6, '(A)') '---- End band energies ----'
      FLUSH(6)
    END IF
    IF (ALLOCATED(hx)) DEALLOCATE(hx)
  END SUBROUTINE k_print_band_energies

  ! Occupied and empty column ranges of one spin. Same layout as
  ! k_hfx_empty_range: empty bands are appended, spin 1 then spin 2.
  SUBROUTINE k_band_range(ispin, i_occ, n_occ, i_empty, n_empty)
    USE kpoint_types, ONLY: k_nempty
    USE electronic_state, ONLY: open_shell, n_el_down, n_el_up, nstate
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ispin
    INTEGER, INTENT(OUT) :: i_occ, n_occ, i_empty, n_empty
    INTEGER :: n_old

    n_empty = k_nempty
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
  END SUBROUTINE k_band_range

  !==========================================================================
  ! k_eigh
  !--------------------------------------------------------------------------
  ! Purpose: eigenvalues and eigenvectors of one Hermitian matrix.
  ! Equation: A = Y diag(eps) Y^H, eps ascending (ZHEEV 'V','U').
  !   The upper triangle is the Hermitian part 0.5*(A + A^H).
  ! Arguments:
  !   n              intent(in)
  !   a(n, n)        intent(inout)  overwritten on rank 1
  !   eps(n)         intent(out)
  !   y(n, n)        intent(out)    eigenvectors when present; may be
  !                                 unallocated on entry, then only eps is
  !                                 returned... Y is always required here.
  !   info           intent(out)    ZHEEV info, broadcast
  ! Parallelisation: rank 1 factorises. Eigenvalues and eigenvectors are
  !   broadcast as reals, so every rank holds the same Y.
  ! Spec section: 5.14. Same rank-1 rule as the guess (5.11 d).
  !==========================================================================
  SUBROUTINE k_eigh(n, a, eps, y, info)
    USE mympi, ONLY: MPI_IBcast, MPI_RBcast, MPI_get_cpuid
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    COMPLEX(dp), INTENT(INOUT) :: a(n, n)
    REAL(dp), INTENT(OUT) :: eps(n)
    COMPLEX(dp), INTENT(OUT) :: y(n, n)
    INTEGER, INTENT(OUT) :: info
    INTEGER :: icpu, i, j, lwork, ibuf(1)
    COMPLEX(dp), ALLOCATABLE :: work(:)
    REAL(dp), ALLOCATABLE :: rwork(:), buf(:)

    DO j = 1, n
      DO i = 1, j - 1
        a(i, j) = 0.5_dp * (a(i, j) + CONJG(a(j, i)))
      END DO
      a(j, j) = CMPLX(REAL(a(j, j), dp), 0.0_dp, KIND=dp)
    END DO
    CALL MPI_get_cpuid(icpu)
    info = 0
    IF (icpu == 1) THEN
      y = a
      lwork = -1
      ALLOCATE(work(1), rwork(MAX(1, 3 * n - 2)))
      CALL ZHEEV('V', 'U', n, y, n, eps, work, lwork, rwork, info)
      lwork = MAX(2 * n, INT(REAL(work(1), dp)))
      DEALLOCATE(work)
      ALLOCATE(work(lwork))
      y = a
      CALL ZHEEV('V', 'U', n, y, n, eps, work, lwork, rwork, info)
      DEALLOCATE(work, rwork)
    END IF
    ibuf(1) = info
    CALL MPI_IBcast(ibuf, 1)
    info = ibuf(1)
    IF (info /= 0) RETURN
    ALLOCATE(buf(n + 2 * n * n))
    IF (icpu == 1) THEN
      buf(1:n) = eps(1:n)
      DO j = 1, n
        DO i = 1, n
          buf(n + 2 * ((j - 1) * n + i) - 1) = REAL(y(i, j), dp)
          buf(n + 2 * ((j - 1) * n + i)) = AIMAG(y(i, j))
        END DO
      END DO
    END IF
    CALL MPI_RBcast(buf, n + 2 * n * n)
    eps(1:n) = buf(1:n)
    DO j = 1, n
      DO i = 1, n
        y(i, j) = CMPLX(buf(n + 2 * ((j - 1) * n + i) - 1), &
                        buf(n + 2 * ((j - 1) * n + i)), KIND=dp)
      END DO
    END DO
    DEALLOCATE(buf)
  END SUBROUTINE k_eigh

END MODULE wfn_opt_k_mod
