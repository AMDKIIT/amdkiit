! -----------------------------------------------------------------------------
! K3 electron density on the k path.
!
! Purpose
!   rho(r) from the k-point orbitals orb_k. One complex orbital per FFT, no
!   two-orbital packing. The result goes into the existing array rho, so
!   rhor2g, eval_pot, cal_vpot_ex and the density-side energies run unchanged.
!
! Public routines
!   eval_density_k — density of one k set (nspin_den = 1 or 2)
!
! Spec sections: 5.5.
! -----------------------------------------------------------------------------
MODULE density_k
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: eval_density_k

CONTAINS

  !==========================================================================
  ! eval_density_k
  !--------------------------------------------------------------------------
  ! Purpose: build rho from orb_k. k counterpart of eval_density.
  ! Equation (5.5): rho_s(r) = sum_k w_k * sum_{n in s} f_n * |u_nk(r)|**2 / Omega,
  !   u_nk(r) = backward FFT of c_nk scattered through fft_idx_k.
  !   Closed shell (one spin): the sum is written into rho(:,1).
  !   Open shell: spin 1 is columns 1:n_el_up and spin 2 is the rest. After the
  !   sum, rho(:,1) = rho(:,1) + rho(:,2) and rho(:,2) stays the down density,
  !   the layout eval_density leaves for rhor2g, eval_pot and cal_vpot_ex.
  ! Arguments: none. Reads orb_k, wk, occ, cell_volume. Writes rho.
  ! Parallelisation: the FFT uses the existing stick distribution; rho is
  !   distributed in real space as on the Gamma path. With one CP group
  !   there is no extra sum. With k pools (K8) only owned k are added, then
  !   rho is summed on cp_inter_grp. Ranks with the same cp_me hold the same
  !   real-space points.
  ! Spec section: 5.5, D6, K8.
  !==========================================================================
  SUBROUTINE eval_density_k()
    USE kpoint_types, ONLY: orb_k, fft_idx_k, ngk_l, nkpt, wk
    USE cell_types, ONLY: cell_volume, NNR1
    USE electronic_state, ONLY: open_shell, n_el_up, nstate, occ, rho
    USE fft_maps, ONLY: max_fft
    USE fft_interface, ONLY: fft_backward
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: cp_inter_grp, n_cp_grps
    USE mympi, ONLY: MPI_GlobSumR2On
    IMPLICIT NONE
    COMPLEX(dp), POINTER :: work(:)
    INTEGER :: ik, n, m, ir, ispin, nspin, nrho
    REAL(dp) :: coef
    REAL(dp), ALLOCATABLE :: rho_col(:)

  CALL tm_start(TM_EVAL_DENSITY_K)   ! timing
    IF (.NOT. ALLOCATED(orb_k)) THEN
      WRITE(6, '(A)') 'eval_density_k: orb_k is not allocated'
      STOP
    END IF

    IF (open_shell) THEN
      rho = 0.0_dp
      ALLOCATE(work(max_fft))
      DO ik = 1, nkpt
        IF (n_cp_grps > 1) THEN
          IF (.NOT. k_pool_owns(ik)) CYCLE
        END IF
        DO n = 1, nstate
          IF (occ(n) == 0.0_dp) CYCLE
          work = (0.0_dp, 0.0_dp)
          DO m = 1, ngk_l(ik)
            work(fft_idx_k(m, ik)) = orb_k(m, n, ik)
          END DO
          CALL fft_backward(work)
          ispin = 1
          IF (n > n_el_up) ispin = 2
          coef = wk(ik) * occ(n) / cell_volume
          DO ir = 1, NNR1
            rho(ir, ispin) = rho(ir, ispin) + coef * (REAL(work(ir), dp)**2 + AIMAG(work(ir))**2)
          END DO
        END DO
      END DO
      DO ir = 1, NNR1
        rho(ir, 1) = rho(ir, 1) + rho(ir, 2)
      END DO
      DEALLOCATE(work)
    ELSE
      rho(:, 1) = 0.0_dp
      ALLOCATE(work(max_fft))
      DO ik = 1, nkpt
        IF (n_cp_grps > 1) THEN
          IF (.NOT. k_pool_owns(ik)) CYCLE
        END IF
        DO n = 1, nstate
          IF (occ(n) == 0.0_dp) CYCLE
          work = (0.0_dp, 0.0_dp)
          DO m = 1, ngk_l(ik)
            work(fft_idx_k(m, ik)) = orb_k(m, n, ik)
          END DO
          CALL fft_backward(work)
          coef = wk(ik) * occ(n) / cell_volume
          DO ir = 1, NNR1
            rho(ir, 1) = rho(ir, 1) + coef * (REAL(work(ir), dp)**2 + AIMAG(work(ir))**2)
          END DO
        END DO
      END DO
      DEALLOCATE(work)
    END IF

    ! Pools: each group held only its k. cp_inter_grp joins the same real-space
    ! points. eloc, Hartree and XC are built from this summed density later
    ! and are not summed again.
    IF (n_cp_grps > 1) THEN
      nspin = 1
      IF (open_shell) nspin = 2
      nrho = INT(NNR1)
      ALLOCATE(rho_col(nrho))
      DO ispin = 1, nspin
        rho_col = rho(1:NNR1, ispin)
        CALL MPI_GlobSumR2On(rho_col, nrho, cp_inter_grp)
        rho(1:NNR1, ispin) = rho_col
      END DO
      DEALLOCATE(rho_col)
    END IF
  CALL tm_stop(TM_EVAL_DENSITY_K)   ! timing
  END SUBROUTINE eval_density_k

END MODULE density_k
