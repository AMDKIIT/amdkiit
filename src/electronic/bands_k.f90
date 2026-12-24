! -----------------------------------------------------------------------------
! TASK: BANDS. Eigenvalues at given k points in the potential of a converged
! density.
!
! Purpose
!   Read rho(G) of an SCF run, build the Kohn-Sham potential once, and
!   diagonalize H at every k point. The density is not updated.
!
! Equations
!   V_s(G) = 4*pi*[rho(G) + rho_ion(G)]/|G|^2 + V_loc(G) + V_xc,s(G),
!   with the G = 0 electrostatic term set to 0, as in the SCF.
!   H_s(k) = |k+G|^2/2 + V_s + sum_ij |beta_i> D_ij <beta_j|
!   H_s(k) c_nks = eps_nks c_nks
!   The zero of eps is the average electrostatic potential of the cell. Only
!   differences between eigenvalues of one cell have a meaning.
!
! With BANDS: DOS or PDOS the eigenvalues of a k mesh also give the density of
! states (dos_write, pdos_k).
!
! Public routines
!   bands_guard — stop on input that this task does not support
!   bands_run   — the calculation
!
! Limits: semilocal functionals. A hybrid needs the exchange operator of the
! orbitals of the SCF mesh at a k outside that mesh, which is not available.
! -----------------------------------------------------------------------------
MODULE bands_k
  USE timers   ! timing report; no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: bands_guard, bands_run

  ! Restarts of the Davidson solver at one k point.
  INTEGER, PARAMETER :: MAX_PASS = 10

CONTAINS

  SUBROUTINE bands_stop(message)
    USE parallel_env, ONLY: ionode
    CHARACTER(LEN=*), INTENT(IN) :: message
    IF (ionode) THEN
      WRITE(6, '(A)') 'ERROR: TASK: BANDS: ' // message
      FLUSH(6)
    END IF
    STOP 1
  END SUBROUTINE bands_stop

  !==========================================================================
  ! bands_guard
  !--------------------------------------------------------------------------
  ! Purpose: stop before any work when the input cannot give bands.
  ! Equation: none.
  ! Arguments: none.
  ! Parallelisation: none. Every rank has read the same input.
  !==========================================================================
  SUBROUTINE bands_guard()
    USE electronic_state, ONLY: hfx_scale, is_hybrid_func, use_ace
    USE kpoint_types, ONLY: kpoints_present, qmesh_set
    USE kpath, ONLY: kpath_present
    USE run_control, ONLY: bands, read_restart, use_mts
    IF (.NOT. kpoints_present) CALL bands_stop('a KPOINTS block (PATH, LIST or MESH) is required')
    IF (is_hybrid_func .OR. hfx_scale > 0.0_dp .OR. use_ace) &
         CALL bands_stop('hybrid functionals are not available')
    IF (bands%dos .AND. kpath_present) &
         CALL bands_stop('DOS and PDOS need KPOINTS: MESH or LIST, not a PATH')
    IF (qmesh_set) CALL bands_stop('QMESH is for hybrid functionals only')
    IF (use_mts) CALL bands_stop('USE_MTS is for molecular dynamics only')
    IF (read_restart) CALL bands_stop('RESTART: READ is not used, the input is the density file')
  END SUBROUTINE bands_guard

  !==========================================================================
  ! bands_run
  !--------------------------------------------------------------------------
  ! Purpose: the non-self-consistent band calculation.
  ! Equation: module header. A pass of davidson_solve_k ends when no
  !   eigenvalue changed by more than DIAGO_THR. The k point is accepted when
  !   the residuals of the NBND printed bands also satisfy
  !   ||H c - eps c||^2 < DIAGO_THR, an estimate of the eigenvalue error in Ha.
  !   Otherwise the solver restarts from its last vectors with a threshold
  !   ten times smaller: a slow eigenvalue can pass the change test early.
  !   A few buffer bands above NBND are solved with a loose threshold. They
  !   are not printed.
  ! Arguments: none.
  ! Parallelisation: k points are shared between MPI groups (k_pool_owns).
  !   Inside a group the plane waves are distributed. The eigenvalues are
  !   summed over the groups at the end.
  !==========================================================================
  SUBROUTINE bands_run()
    USE apply_h_k_mod, ONLY: apply_H_k_iface, k_apply_ik, k_apply_ispin
    USE bands_write, ONLY: bands_write_files, bands_write_gap
    USE cell_types, ONLY: g0_ip, g0_stat, twopibya2
    USE davidson_solver, ONLY: davidson_solve_k
    USE density, ONLY: rhog2r
    USE dos_write, ONLY: dos_write_charges, dos_write_files
    USE density_io, ONLY: density_read
    USE electronic_state, ONLY: n_el_down, n_el_up, nspin_den, nstate, open_shell
    USE ions_types, ONLY: eigrxvps
    USE kpoint_types, ONLY: hgk, ngk, ngk_l, ngkx_l, nkpt
    USE kpoints, ONLY: k_pool_owns
    USE mympi, ONLY: MPI_GlobSumR2, MPI_GlobSumR2On, MPI_RBcasts
    USE parallel_env, ONLY: cp_inter_grp, ionode, n_cp_grps
    USE pdos_k, ONLY: pdos_basis, pdos_nao, pdos_project, pdos_setup
    USE potential, ONLY: eval_pot
    USE restart_write_mod, ONLY: maxruntime_reached
    USE run_control, ONLY: bands, dav
    USE wfn_initialize_k, ONLY: k_guess_one
    USE xc, ONLY: cal_vpot_ex
    INTEGER :: nbnd, nb, nocc(2), ik, is, n, m, nloc, pass, n_hpsi, n_notconv, n_iter, nk_done
    REAL(dp) :: vloc_avg, worst, ethr
    REAL(dp), ALLOCATABLE :: eps(:, :, :), res(:, :), passes(:, :), proj(:, :, :, :)
    REAL(dp), ALLOCATABLE :: e_all(:), r2(:), kin(:), h_diag(:)
    COMPLEX(dp), ALLOCATABLE :: psi(:, :), hpsi(:, :)

    CALL tm_start(TM_BANDS_DIAG)   ! timing
    nocc = nstate
    IF (open_shell) nocc = (/ n_el_up, n_el_down /)
    nbnd = bands%nbnd
    IF (nbnd < 0) nbnd = MAXVAL(nocc) + MAX(4, (MAXVAL(nocc) + 9) / 10)
    nb = nbnd + MAX(4, nbnd / 5)
    IF (bands%dos .AND. nbnd < MAXVAL(nocc)) CALL bands_stop('DOS needs NBND >= the occupied bands')
    IF (nb > MINVAL(ngk(1:nkpt))) CALL bands_stop('NBND is too large for the plane-wave basis')

    IF (ionode) THEN
      WRITE(6, '(A)') REPEAT('*', 93)
      WRITE(6, '(A)') 'BAND CALCULATION AT FIXED DENSITY'
      WRITE(6, '(A,I0,A,I0,A,I0,A,ES10.2)') '  k points = ', nkpt, ', bands per spin = ', nbnd, &
           ', buffer bands = ', nb - nbnd, ', DIAGO_THR (Ha) = ', bands%diago_thr
    END IF

    ! The potential of the density in the file. initialize left the one of the
    ! superposition of atoms.
    CALL density_read(bands%density_file)
    CALL rhog2r
    CALL eval_pot
    CALL cal_vpot_ex

    vloc_avg = 0.0_dp
    IF (g0_stat) vloc_avg = REAL(eigrxvps(1), dp)
    CALL MPI_RBcasts(vloc_avg, g0_ip)

    ALLOCATE(eps(nbnd, nkpt, nspin_den), res(nkpt, nspin_den), passes(nkpt, nspin_den))
    ALLOCATE(e_all(nb), r2(nbnd), kin(ngkx_l), h_diag(ngkx_l), psi(ngkx_l, nb), hpsi(ngkx_l, nb))
    eps = 0.0_dp
    res = 0.0_dp
    passes = 0.0_dp
    IF (bands%pdos) CALL pdos_setup
    ALLOCATE(proj(pdos_nao, nbnd, nkpt, nspin_den))
    proj = 0.0_dp
    nk_done = nkpt
    DO ik = 1, nkpt
      ! The groups take the k points in turn, so all of them are here together
      ! once per round, and the k points before this one are complete.
      IF (MOD(ik - 1, n_cp_grps) == 0) THEN
        IF (maxruntime_reached(ik)) THEN
          nk_done = ik - 1
          EXIT
        END IF
      END IF
      IF (.NOT. k_pool_owns(ik)) CYCLE
      nloc = ngk_l(ik)
      DO m = 1, nloc
        kin(m) = 0.5_dp * twopibya2 * hgk(m, ik)
        h_diag(m) = kin(m) + vloc_avg
      END DO
      k_apply_ik = ik
      IF (bands%pdos) CALL pdos_basis(ik)
      DO is = 1, nspin_den
        k_apply_ispin = is
        CALL k_guess_one(ik, is, nb, psi)
        ethr = bands%diago_thr
        DO pass = 1, MAX_PASS
          CALL davidson_solve_k(nloc, ngkx_l, nb, nbnd, psi, e_all, h_diag(1:nloc), &
               kin(1:nloc), ethr, dav%ndim, dav%it_max, TRIM(dav%precond), &
               apply_H_k_iface, n_hpsi, n_notconv, n_iter, hpsi)
          DO n = 1, nbnd
            r2(n) = 0.0_dp
            DO m = 1, nloc
              r2(n) = r2(n) + ABS(hpsi(m, n) - e_all(n) * psi(m, n))**2
            END DO
          END DO
          CALL MPI_GlobSumR2(r2, nbnd)
          IF (MAXVAL(r2) < bands%diago_thr) EXIT
          ethr = MAX(0.1_dp * ethr, 1.0e-15_dp)
        END DO
        eps(:, ik, is) = e_all(1:nbnd)
        IF (bands%pdos) CALL pdos_project(ik, nbnd, psi, proj(:, :, ik, is))
        res(ik, is) = SQRT(MAXVAL(r2))
        passes(ik, is) = REAL(MIN(pass, MAX_PASS), dp)
      END DO
    END DO
    IF (n_cp_grps > 1) THEN
      CALL MPI_GlobSumR2On(eps, SIZE(eps), cp_inter_grp)
      CALL MPI_GlobSumR2On(res, SIZE(res), cp_inter_grp)
      CALL MPI_GlobSumR2On(passes, SIZE(passes), cp_inter_grp)
      IF (bands%pdos) CALL MPI_GlobSumR2On(proj, SIZE(proj), cp_inter_grp)
    END IF
    DEALLOCATE(e_all, r2, kin, h_diag, psi, hpsi)
    CALL tm_stop(TM_BANDS_DIAG)   ! timing

    worst = MAXVAL(res)
    IF (bands%dos .OR. bands%pdos) CALL tm_start(TM_BANDS_DOS)   ! timing
    IF (ionode) THEN
      WRITE(6, '(A,ES10.2,A,I0)') '  Largest residual |H psi - eps psi| (Ha) = ', worst, &
           ', most solver passes at one k = ', NINT(MAXVAL(passes))
      DO is = 1, nspin_den
        DO ik = 1, nkpt
          IF (res(ik, is)**2 >= bands%diago_thr) WRITE(6, '(A,I0,A,I0,A,ES10.2)') &
               'WARNING: bands not converged at k point ', ik, ', spin ', is, ': residual = ', res(ik, is)
        END DO
      END DO
      IF (nk_done < nkpt) THEN
        WRITE(6, '(A,I0,A,I0,A)') 'WARNING: only the first ', nk_done, ' of ', nkpt, &
             ' k points are done (MAXRUNTIME). The gap, DOS and PDOS are not computed.'
        IF (nk_done > 0) CALL bands_write_files(nbnd, nspin_den, eps, nk_done)
      ELSE
        CALL bands_write_files(nbnd, nspin_den, eps, nkpt)
        CALL bands_write_gap(nbnd, nspin_den, nocc, eps)
        IF (bands%dos) CALL dos_write_files(nbnd, nspin_den, nocc, eps, pdos_nao, proj)
        IF (bands%pdos) CALL dos_write_charges(nbnd, nspin_den, nocc, pdos_nao, proj)
      END IF
      WRITE(6, '(A)') REPEAT('*', 93)
      FLUSH(6)
    END IF
    IF (bands%dos .OR. bands%pdos) CALL tm_stop(TM_BANDS_DOS)   ! timing
    DEALLOCATE(eps, res, passes, proj)
  END SUBROUTINE bands_run

END MODULE bands_k
