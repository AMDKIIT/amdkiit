! -----------------------------------------------------------------------------
! K1 k-point set, folding, and the compact |k+G| basis.
!
! Purpose
!   Build the Monkhorst-Pack or explicit k list (D3, D7), fold each k to the
!   shortest equivalent vector, and index the active plane waves of every k
!   (D2, section 5.2). The Gamma G-list builder is not modified. On the k
!   path the caller temporarily stores Gcut_list in Gcutoff%pw while that
!   builder runs, then restores the physical cutoff.
!
! Public routines
!   kpt_setup, kpt_apply_list_cutoff, kpt_restore_cutoff
!   kpt_build_basis, kpt_check_basis, kpt_report, kpt_fold_one, kpt_cart_to_crystal
!
! Spec sections: D2, D3, D7, 5.2, 5.3 (index check only).
! -----------------------------------------------------------------------------
MODULE kpoints
  USE kinds, ONLY: dp
  USE kpoint_types
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: kpt_setup, kpt_apply_list_cutoff, kpt_restore_cutoff
  PUBLIC :: kpt_build_basis, kpt_check_basis, kpt_report, kpt_fold_one, kpt_cart_to_crystal
  PUBLIC :: k_pool_owns, kpt_refresh_cell

  ! Physical wavefunction cutoff, (2*pi/a)**2. Kept here so the basis test
  ! still uses Gcut after Gcutoff%pw has been restored.
  REAL(dp) :: gcut_pw = 0.0_dp
  REAL(dp) :: gcut_saved = 0.0_dp
  LOGICAL :: cutoff_swapped = .FALSE.

CONTAINS

  !==========================================================================
  ! kpt_token
  !--------------------------------------------------------------------------
  ! Purpose: Fortran ES24.16 token with no leading blanks, for the K1 report.
  ! Equation: none.
  ! Arguments: value, real scalar, Hartree or code units as printed by the caller.
  ! Parallelisation: none.
  ! Spec section: K1 report.
  !==========================================================================
  FUNCTION kpt_token(value) RESULT(token)
    REAL(dp), INTENT(IN) :: value
    CHARACTER(LEN=24) :: token
    WRITE(token, '(ES24.16)') value
    token = ADJUSTL(token)
  END FUNCTION kpt_token

  !==========================================================================
  ! k_pool_owns
  !--------------------------------------------------------------------------
  ! Purpose: true when this CP group computes k point ik.
  ! Equation (D6, K8): group g owns ik when MOD(ik-1, n_cp_grps) = cp_grp_id.
  !   n_cp_grps = 1 owns every ik, so the existing loops are unchanged.
  ! Arguments:
  !   ik  intent(in)  k index, 1..nkpt (the stored set)
  ! Parallelisation: none. cp_grp_id is 0-based and the same on every rank
  !   of the group.
  ! Spec section: D6, K8.
  !==========================================================================
  LOGICAL FUNCTION k_pool_owns(ik)
    USE parallel_env, ONLY: cp_grp_id, n_cp_grps
    INTEGER, INTENT(IN) :: ik
    IF (n_cp_grps <= 1) THEN
      k_pool_owns = .TRUE.
    ELSE
      k_pool_owns = (MOD(ik - 1, n_cp_grps) == cp_grp_id)
    END IF
  END FUNCTION k_pool_owns

  !==========================================================================
  ! kpt_monkhorst_pack
  !--------------------------------------------------------------------------
  ! Purpose: Gamma-centred Monkhorst-Pack mesh, optional half-step shift.
  ! Equation (D3): kf_i = (j_i + s_i/2) / n_i, j_i = 0..n_i-1,
  !   w_k = 1/(n1*n2*n3). j1 is slowest and j3 is fastest.
  ! Arguments:
  !   mesh(3), shift(3)  intent(in)   integer grid and shift (shift is 0 or 1)
  !   xkf(3, n1*n2*n3)   intent(out)  crystal coordinates
  !   wk(n1*n2*n3)       intent(out)  weights
  ! Parallelisation: none. Every rank builds the same list.
  ! Spec section: D3.
  !==========================================================================
  SUBROUTINE kpt_monkhorst_pack(mesh, shift, xkf, wk)
    INTEGER, INTENT(IN) :: mesh(3), shift(3)
    REAL(dp), INTENT(OUT) :: xkf(3, mesh(1)*mesh(2)*mesh(3))
    REAL(dp), INTENT(OUT) :: wk(mesh(1)*mesh(2)*mesh(3))
    INTEGER :: j1, j2, j3, ik
    REAL(dp) :: wone
    wone = 1.0_dp / REAL(mesh(1)*mesh(2)*mesh(3), dp)
    ik = 0
    DO j1 = 0, mesh(1) - 1
      DO j2 = 0, mesh(2) - 1
        DO j3 = 0, mesh(3) - 1
          ik = ik + 1
          xkf(1, ik) = (REAL(j1, dp) + 0.5_dp*REAL(shift(1), dp)) / REAL(mesh(1), dp)
          xkf(2, ik) = (REAL(j2, dp) + 0.5_dp*REAL(shift(2), dp)) / REAL(mesh(2), dp)
          xkf(3, ik) = (REAL(j3, dp) + 0.5_dp*REAL(shift(3), dp)) / REAL(mesh(3), dp)
          wk(ik) = wone
        END DO
      END DO
    END DO
  END SUBROUTINE kpt_monkhorst_pack

  !==========================================================================
  ! kpt_renormalise_weights
  !--------------------------------------------------------------------------
  ! Purpose: make an explicit k-list weight sum equal to 1.
  ! Equation (D3): w_k <- w_k / sum(w). Non-positive weights are rejected.
  ! Arguments: n intent(in); wk(n) intent(inout), dimensionless.
  ! Parallelisation: none.
  ! Spec section: D3.
  !==========================================================================
  SUBROUTINE kpt_renormalise_weights(n, wk)
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(INOUT) :: wk(n)
    INTEGER :: ik
    REAL(dp) :: wsum
    wsum = 0.0_dp
    DO ik = 1, n
      IF (wk(ik) <= 0.0_dp) THEN
        WRITE(6, '(A)') 'KPOINTS: weights must be positive'
        STOP
      END IF
      wsum = wsum + wk(ik)
    END DO
    IF (wsum <= 0.0_dp) THEN
      WRITE(6, '(A)') 'KPOINTS: weight sum must be positive'
      STOP
    END IF
    wk(1:n) = wk(1:n) / wsum
  END SUBROUTINE kpt_renormalise_weights

  !==========================================================================
  ! kpt_fold_one
  !--------------------------------------------------------------------------
  ! Purpose: fold one crystal k to the shortest Cartesian image.
  ! Equation (D3): k = kf1*b1 + kf2*b2 + kf3*b3, then subtract the
  !   G0 = n1*b1+n2*b2+n3*b3 of least |k-G0|. n_i runs from -limit..limit,
  !   limit starts at 2, n1 fastest (n3, then n2, then n1). An equal length
  !   keeps the first hit. If the winner lies on the edge, the next shell is
  !   searched and only a strictly shorter vector replaces it.
  !   do_fold false stores kf and k = B*kf with no search.
  ! Arguments:
  !   kf(3)        intent(in)   crystal coordinate
  !   b_cell(3,3)  intent(in)   reciprocal vectors as columns, units 2*pi/a
  !   do_fold      intent(in)   FOLD_TO_BZ
  !   kf_out(3)    intent(out)  folded crystal coordinate
  !   xk_out(3)    intent(out)  Cartesian k, units 2*pi/a
  ! Parallelisation: none. The search order is fixed, so every rank agrees.
  ! Spec section: D3.
  !==========================================================================
  SUBROUTINE kpt_fold_one(kf, b_cell, do_fold, kf_out, xk_out)
    REAL(dp), INTENT(IN) :: kf(3), b_cell(3, 3)
    LOGICAL, INTENT(IN) :: do_fold
    REAL(dp), INTENT(OUT) :: kf_out(3), xk_out(3)
    INTEGER :: n1, n2, n3, limit, best_n(3)
    REAL(dp) :: kcart(3), trial(3), norm, best_norm, best_k(3)
    INTEGER, PARAMETER :: limit_max = 32

    kcart = MATMUL(b_cell, kf)
    IF (.NOT. do_fold) THEN
      kf_out = kf
      xk_out = kcart
      RETURN
    END IF

    limit = 2
    best_norm = HUGE(1.0_dp)
    best_n = 0
    best_k = kcart
    DO n3 = -limit, limit
      DO n2 = -limit, limit
        DO n1 = -limit, limit
          trial = kcart - MATMUL(b_cell, REAL((/n1, n2, n3/), dp))
          norm = DOT_PRODUCT(trial, trial)
          IF (norm < best_norm) THEN
            best_norm = norm
            best_n = (/n1, n2, n3/)
            best_k = trial
          END IF
        END DO
      END DO
    END DO
    DO WHILE (MAXVAL(ABS(best_n)) == limit)
      limit = limit + 1
      IF (limit > limit_max) THEN
        WRITE(6, '(A)') 'KPOINTS: folding search stayed on the edge of the box'
        STOP
      END IF
      DO n3 = -limit, limit
        DO n2 = -limit, limit
          DO n1 = -limit, limit
            IF (MAX(ABS(n1), ABS(n2), ABS(n3)) < limit) CYCLE
            trial = kcart - MATMUL(b_cell, REAL((/n1, n2, n3/), dp))
            norm = DOT_PRODUCT(trial, trial)
            IF (norm < best_norm) THEN
              best_norm = norm
              best_n = (/n1, n2, n3/)
              best_k = trial
            END IF
          END DO
        END DO
      END DO
    END DO
    kf_out = kf - REAL(best_n, dp)
    xk_out = best_k
  END SUBROUTINE kpt_fold_one

  !==========================================================================
  ! kpt_setup
  !--------------------------------------------------------------------------
  ! Purpose: fold the parsed k list and set kmax and Gcut_list.
  ! Equation (D2): Gcut_list = (sqrt(Gcut) + kmax)**2.
  !   When kmax = 0 this stores Gcut itself, so the G-list cutoff is the
  !   same number the Gamma path uses.
  !   Stop when Gcut_list > Gcutoff%rho.
  ! Arguments:
  !   b_cell(3,3)  intent(in)  reciprocal vectors, columns, units 2*pi/a
  !   gcut         intent(in)  physical Gcutoff%pw, units (2*pi/a)**2
  !   gcut_rho     intent(in)  Gcutoff%rho, same units
  ! Parallelisation: every rank builds the same list. No MPI.
  ! Spec section: D2, D3.
  !==========================================================================
  SUBROUTINE kpt_setup(b_cell, gcut, gcut_rho)
    REAL(dp), INTENT(IN) :: b_cell(3, 3)
    REAL(dp), INTENT(IN) :: gcut, gcut_rho
    INTEGER :: ik
    REAL(dp) :: knorm
    IF (.NOT. kpoints_present) RETURN
    gcut_pw = gcut
    IF (.NOT. kpt_from_list) THEN
      nkpt = kpt_mesh(1)*kpt_mesh(2)*kpt_mesh(3)
      ALLOCATE(xkf_in(3, nkpt), wk(nkpt))
      CALL kpt_monkhorst_pack(kpt_mesh, kpt_shift, xkf_in, wk)
    ELSE
      CALL kpt_renormalise_weights(nkpt, wk)
    END IF
    ALLOCATE(xkf(3, nkpt), xk(3, nkpt))
    kmax = 0.0_dp
    DO ik = 1, nkpt
      CALL kpt_fold_one(xkf_in(:, ik), b_cell, fold_to_bz, xkf(:, ik), xk(:, ik))
      knorm = SQRT(DOT_PRODUCT(xk(:, ik), xk(:, ik)))
      IF (knorm > kmax) kmax = knorm
    END DO
    CALL kpt_reduce_time_reversal()
    IF (kmax == 0.0_dp) THEN
      gcut_list = gcut
    ELSE
      gcut_list = (SQRT(gcut) + kmax)**2
    END IF
    IF (gcut_list > gcut_rho) THEN
      WRITE(6, '(A)') 'KPOINTS: Gcut_list exceeds the density cutoff'
      WRITE(6, '(A,4ES16.8)') '  kmax, Gcut, Gcut_list, Gcutoff%rho = ', &
           kmax, gcut, gcut_list, gcut_rho
      STOP
    END IF
    CALL k_qmesh_setup(b_cell)
  END SUBROUTINE kpt_setup

  ! After the cell moved, Cartesian k and the G-list cutoff follow the new
  ! reciprocal vectors. Crystal coordinates stay. Call before rebuilding G.
  SUBROUTINE kpt_refresh_cell(b_new, gcut_rho)
    USE cell_types, ONLY: Gcutoff
    REAL(dp), INTENT(IN) :: b_new(3, 3), gcut_rho
    INTEGER :: ik
    REAL(dp) :: knorm

    IF (.NOT. kpoints_present) RETURN
    kmax = 0.0_dp
    DO ik = 1, nkpt
      xk(:, ik) = MATMUL(b_new, xkf(:, ik))
      knorm = SQRT(DOT_PRODUCT(xk(:, ik), xk(:, ik)))
      IF (knorm > kmax) kmax = knorm
    END DO
    IF (ALLOCATED(xk_full)) THEN
      ! xk_full holds the mesh before time-reversal reduction. Its crystal
      ! coordinates are recovered from the Cartesian vectors only through the
      ! caller, which updates xk_full in cell_apply. Recompute kmax from it.
      DO ik = 1, nk_full
        knorm = SQRT(DOT_PRODUCT(xk_full(:, ik), xk_full(:, ik)))
        IF (knorm > kmax) kmax = knorm
      END DO
    END IF
    IF (kmax == 0.0_dp) THEN
      gcut_list = gcut_pw
    ELSE
      gcut_list = (SQRT(gcut_pw) + kmax)**2
    END IF
    IF (gcut_list > gcut_rho) THEN
      WRITE(6, '(A)') 'KPOINTS: after the cell change, Gcut_list exceeds the density cutoff'
      WRITE(6, '(A,4ES16.8)') '  kmax, Gcut, Gcut_list, Gcutoff%rho = ', &
           kmax, gcut_pw, gcut_list, Gcutoff%rho
      STOP
    END IF
    CALL k_qmesh_setup(b_new)
  END SUBROUTINE kpt_refresh_cell

  !==========================================================================
  ! kpt_reduce_time_reversal
  !--------------------------------------------------------------------------
  ! Purpose: optional inversion reduction of a folded MESH. The SCF keeps the
  !   stored set. HFX keeps the full mesh in xk_full.
  ! Equation (D3, K8): the partner of a folded k is -k, not folded again.
  !   A distinct partner keeps the earlier mesh index and adds the partner
  !   weight (the mesh weight is 1/N, so the kept weight is 2/N). k = -k,
  !   and a -k that is not in the mesh, keeps its weight 1/N.
  !   With the flag off, nk_full = nkpt and every point maps to itself.
  ! Arguments: none. Reads xk, wk, kpt_time_reversal. Writes the stored
  !   xk, xkf, xkf_in, wk, nkpt, and the full-mesh maps.
  ! Parallelisation: every rank builds the same list. The ionode prints
  !   K8_TR full= stored=.
  ! Spec section: D3, K8.
  !==========================================================================
  SUBROUTINE kpt_reduce_time_reversal()
    USE parallel_env, ONLY: ionode
    INTEGER :: ik, iq, j, kept
    INTEGER, ALLOCATABLE :: new_of_old(:)
    REAL(dp) :: diff
    REAL(dp), PARAMETER :: partner_tol = 1.0e-8_dp
    REAL(dp), ALLOCATABLE :: xk_new(:, :), xkf_new(:, :), xkfin_new(:, :), wk_new(:)
    LOGICAL, ALLOCATABLE :: drop(:)

    IF (kpt_time_reversal .AND. kpt_from_list) THEN
      WRITE(6, '(A)') 'KPOINTS: TIME_REVERSAL is MESH only'
      STOP
    END IF
    nk_full = nkpt
    IF (ALLOCATED(xk_full)) DEALLOCATE(xk_full)
    IF (ALLOCATED(tr_store)) DEALLOCATE(tr_store)
    IF (ALLOCATED(tr_partner)) DEALLOCATE(tr_partner)
    ALLOCATE(xk_full(3, nk_full), tr_store(nk_full), tr_partner(nk_full))
    xk_full = xk
    tr_partner = .FALSE.

    IF (.NOT. kpt_time_reversal) THEN
      DO ik = 1, nk_full
        tr_store(ik) = ik
      END DO
    ELSE
      ALLOCATE(drop(nk_full))
      drop = .FALSE.
      DO ik = 1, nk_full
        IF (drop(ik)) CYCLE
        j = 0
        DO iq = 1, nk_full
          diff = ABS(xk(1, iq) + xk(1, ik)) + ABS(xk(2, iq) + xk(2, ik)) + &
               ABS(xk(3, iq) + xk(3, ik))
          IF (diff < partner_tol) THEN
            j = iq
            EXIT
          END IF
        END DO
        IF (j == 0 .OR. j == ik) CYCLE
        IF (j > ik) THEN
          wk(ik) = wk(ik) + wk(j)
          drop(j) = .TRUE.
        ELSE
          drop(ik) = .TRUE.
          IF (.NOT. drop(j)) wk(j) = wk(j) + wk(ik)
        END IF
      END DO

      kept = 0
      DO ik = 1, nk_full
        IF (.NOT. drop(ik)) kept = kept + 1
      END DO
      IF (kept < 1) THEN
        WRITE(6, '(A)') 'KPOINTS: time reversal removed every k point'
        STOP
      END IF
      ALLOCATE(new_of_old(nk_full))
      ALLOCATE(xk_new(3, kept), xkf_new(3, kept), xkfin_new(3, kept), wk_new(kept))
      new_of_old = 0
      kept = 0
      DO ik = 1, nk_full
        IF (.NOT. drop(ik)) THEN
          kept = kept + 1
          new_of_old(ik) = kept
          xk_new(:, kept) = xk(:, ik)
          xkf_new(:, kept) = xkf(:, ik)
          xkfin_new(:, kept) = xkf_in(:, ik)
          wk_new(kept) = wk(ik)
        END IF
      END DO
      DO ik = 1, nk_full
        IF (.NOT. drop(ik)) THEN
          tr_store(ik) = new_of_old(ik)
          tr_partner(ik) = .FALSE.
        ELSE
          j = 0
          DO iq = 1, nk_full
            IF (drop(iq)) CYCLE
            diff = ABS(xk(1, iq) + xk(1, ik)) + ABS(xk(2, iq) + xk(2, ik)) + &
                 ABS(xk(3, iq) + xk(3, ik))
            IF (diff < partner_tol) THEN
              j = iq
              EXIT
            END IF
          END DO
          IF (j == 0) THEN
            WRITE(6, '(A)') 'KPOINTS: time-reversal partner was not kept'
            STOP
          END IF
          tr_store(ik) = new_of_old(j)
          tr_partner(ik) = .TRUE.
        END IF
      END DO
      DEALLOCATE(xk, xkf, xkf_in, wk)
      ALLOCATE(xk(3, kept), xkf(3, kept), xkf_in(3, kept), wk(kept))
      xk = xk_new
      xkf = xkf_new
      xkf_in = xkfin_new
      wk = wk_new
      nkpt = kept
      DEALLOCATE(drop, new_of_old, xk_new, xkf_new, xkfin_new, wk_new)
    END IF

    IF (ionode) THEN
      WRITE(6, '(A,I0,A,I0)') 'K8_TR full=', nk_full, ' stored=', nkpt
      FLUSH(6)
    END IF
  END SUBROUTINE kpt_reduce_time_reversal

  !==========================================================================
  ! k_qmesh_setup
  !--------------------------------------------------------------------------
  ! Purpose: check an optional coarser exchange mesh and record k-q.
  ! Equation (Appendix B, K8): q is the Gamma-centred mesh of QMESH, shift 0,
  !   each q the shortest vector. N_q = n1*n2*n3 and w_q = 1/N_q. For every
  !   full-mesh k, the folded k-q must equal a full-mesh k. A miss stops.
  !   When the counts equal the k mesh, the exchange sum is the existing one
  !   and the map is not kept.
  ! Arguments:
  !   b_cell(3,3)  intent(in)  reciprocal vectors, columns, units 2*pi/a
  ! Parallelisation: every rank builds the same map. ionode prints K8_QMESH.
  ! Spec section: K8, Appendix B, D4.
  !==========================================================================
  SUBROUTINE k_qmesh_setup(b_cell)
    USE parallel_env, ONLY: ionode
    REAL(dp), INTENT(IN) :: b_cell(3, 3)
    INTEGER :: ifull, iq, j, j1, j2, j3, found
    REAL(dp) :: qf(3), qf_out(3), qcart(3), kf(3), kf_out(3), k_out(3), diff
    REAL(dp), PARAMETER :: partner_tol = 1.0e-8_dp

    qmesh_coarse = .FALSE.
    IF (ALLOCATED(kq_map)) DEALLOCATE(kq_map)
    IF (.NOT. qmesh_set) RETURN
    IF (kpt_from_list) THEN
      WRITE(6, '(A)') 'KPOINTS: QMESH is MESH only'
      STOP
    END IF

    nq_mesh = qmesh(1) * qmesh(2) * qmesh(3)
    ALLOCATE(kq_map(nk_full, nq_mesh))
    iq = 0
    DO j3 = 0, qmesh(3) - 1
      DO j2 = 0, qmesh(2) - 1
        DO j1 = 0, qmesh(1) - 1
          iq = iq + 1
          qf(1) = REAL(j1, dp) / REAL(qmesh(1), dp)
          qf(2) = REAL(j2, dp) / REAL(qmesh(2), dp)
          qf(3) = REAL(j3, dp) / REAL(qmesh(3), dp)
          CALL kpt_fold_one(qf, b_cell, .TRUE., qf_out, qcart)
          DO ifull = 1, nk_full
            CALL kpt_cart_to_crystal(b_cell, xk_full(:, ifull) - qcart, kf)
            CALL kpt_fold_one(kf, b_cell, fold_to_bz, kf_out, k_out)
            found = 0
            DO j = 1, nk_full
              diff = ABS(xk_full(1, j) - k_out(1)) + ABS(xk_full(2, j) - k_out(2)) + &
                   ABS(xk_full(3, j) - k_out(3))
              IF (diff < partner_tol) THEN
                found = j
                EXIT
              END IF
            END DO
            IF (found == 0) THEN
              WRITE(6, '(A)') 'KPOINTS: k-q is not a k point of the full mesh'
              STOP
            END IF
            kq_map(ifull, iq) = found
          END DO
        END DO
      END DO
    END DO
    IF (iq /= nq_mesh) THEN
      WRITE(6, '(A)') 'KPOINTS: QMESH count differs from n1*n2*n3'
      STOP
    END IF

    qmesh_coarse = (qmesh(1) /= kpt_mesh(1) .OR. qmesh(2) /= kpt_mesh(2) .OR. &
         qmesh(3) /= kpt_mesh(3))
    IF (.NOT. qmesh_coarse) DEALLOCATE(kq_map)
    IF (ionode) THEN
      WRITE(6, '(A,I0)') 'K8_QMESH nq=', nq_mesh
      FLUSH(6)
    END IF
  END SUBROUTINE k_qmesh_setup

  !==========================================================================
  ! kpt_cart_to_crystal
  !--------------------------------------------------------------------------
  ! Purpose: crystal coordinates of one Cartesian k.
  ! Equation: k = b_cell * kf, with the reciprocal vectors as the columns
  !   of b_cell. kf = inverse(b_cell) * k.
  ! Arguments:
  !   b_cell(3,3)  intent(in)   reciprocal vectors, columns, units 2*pi/a
  !   kcart(3)     intent(in)   Cartesian k, units 2*pi/a
  !   kf(3)        intent(out)  crystal coordinates
  ! Parallelisation: none.
  ! Spec section: D3, K8.
  !==========================================================================
  SUBROUTINE kpt_cart_to_crystal(b_cell, kcart, kf)
    REAL(dp), INTENT(IN) :: b_cell(3, 3), kcart(3)
    REAL(dp), INTENT(OUT) :: kf(3)
    REAL(dp) :: det, inv(3, 3), trial(3)
    det = b_cell(1, 1) * (b_cell(2, 2) * b_cell(3, 3) - b_cell(2, 3) * b_cell(3, 2)) &
         - b_cell(1, 2) * (b_cell(2, 1) * b_cell(3, 3) - b_cell(2, 3) * b_cell(3, 1)) &
         + b_cell(1, 3) * (b_cell(2, 1) * b_cell(3, 2) - b_cell(2, 2) * b_cell(3, 1))
    IF (ABS(det) < 1.0e-14_dp) THEN
      WRITE(6, '(A)') 'KPOINTS: reciprocal cell is singular'
      STOP
    END IF
    inv(1, 1) = (b_cell(2, 2) * b_cell(3, 3) - b_cell(2, 3) * b_cell(3, 2)) / det
    inv(1, 2) = (b_cell(1, 3) * b_cell(3, 2) - b_cell(1, 2) * b_cell(3, 3)) / det
    inv(1, 3) = (b_cell(1, 2) * b_cell(2, 3) - b_cell(1, 3) * b_cell(2, 2)) / det
    inv(2, 1) = (b_cell(2, 3) * b_cell(3, 1) - b_cell(2, 1) * b_cell(3, 3)) / det
    inv(2, 2) = (b_cell(1, 1) * b_cell(3, 3) - b_cell(1, 3) * b_cell(3, 1)) / det
    inv(2, 3) = (b_cell(1, 3) * b_cell(2, 1) - b_cell(1, 1) * b_cell(2, 3)) / det
    inv(3, 1) = (b_cell(2, 1) * b_cell(3, 2) - b_cell(2, 2) * b_cell(3, 1)) / det
    inv(3, 2) = (b_cell(1, 2) * b_cell(3, 1) - b_cell(1, 1) * b_cell(3, 2)) / det
    inv(3, 3) = (b_cell(1, 1) * b_cell(2, 2) - b_cell(1, 2) * b_cell(2, 1)) / det
    kf = MATMUL(inv, kcart)
    trial = MATMUL(b_cell, kf)
    IF (ABS(trial(1) - kcart(1)) + ABS(trial(2) - kcart(2)) + &
         ABS(trial(3) - kcart(3)) > 1.0e-8_dp) THEN
      WRITE(6, '(A)') 'KPOINTS: crystal coordinate of k-q did not invert'
      STOP
    END IF
  END SUBROUTINE kpt_cart_to_crystal

  !==========================================================================
  ! kpt_apply_list_cutoff
  !--------------------------------------------------------------------------
  ! Purpose: point the existing G-list builder at Gcut_list.
  ! Equation: Gcutoff%pw <- Gcut_list for the following set_ngvectors /
  !   set_reciprocal calls only. The Gamma path must not call this.
  ! Arguments: gcut_pw_inout intent(inout), the module Gcutoff%pw.
  ! Parallelisation: none.
  ! Spec section: D2.
  !==========================================================================
  SUBROUTINE kpt_apply_list_cutoff(gcut_pw_inout)
    REAL(dp), INTENT(INOUT) :: gcut_pw_inout
    gcut_saved = gcut_pw_inout
    gcut_pw_inout = gcut_list
    cutoff_swapped = .TRUE.
  END SUBROUTINE kpt_apply_list_cutoff

  !==========================================================================
  ! kpt_restore_cutoff
  !--------------------------------------------------------------------------
  ! Purpose: put the physical wavefunction cutoff back into Gcutoff%pw.
  ! Equation: Gcutoff%pw <- saved Gcut.
  ! Arguments: gcut_pw_inout intent(out).
  ! Parallelisation: none.
  ! Spec section: D2.
  !==========================================================================
  SUBROUTINE kpt_restore_cutoff(gcut_pw_inout)
    REAL(dp), INTENT(OUT) :: gcut_pw_inout
    IF (.NOT. cutoff_swapped) THEN
      WRITE(6, '(A)') 'KPOINTS: cutoff restore without a saved Gcut'
      STOP
    END IF
    gcut_pw_inout = gcut_saved
    cutoff_swapped = .FALSE.
  END SUBROUTINE kpt_restore_cutoff

  !==========================================================================
  ! kpt_padding_max
  !--------------------------------------------------------------------------
  ! Purpose: largest absolute value in the unused rows of the basis arrays.
  ! Equation: rows m = ngk_l(ik)+1 .. ngkx_l must stay 0 (D2).
  ! Arguments: none. Reads igk, fft_idx_k, hgk.
  ! Parallelisation: local. No MPI.
  ! Spec section: D2.
  !==========================================================================
  FUNCTION kpt_padding_max() RESULT(pmax)
    REAL(dp) :: pmax
    INTEGER :: ik, m
    pmax = 0.0_dp
    IF (.NOT. ALLOCATED(igk)) RETURN
    DO ik = 1, nkpt
      DO m = ngk_l(ik) + 1, ngkx_l
        pmax = MAX(pmax, ABS(hgk(m, ik)), &
                   REAL(ABS(igk(m, ik)), dp), REAL(ABS(fft_idx_k(m, ik)), dp))
      END DO
    END DO
  END FUNCTION kpt_padding_max

  !==========================================================================
  ! kpt_build_basis
  !--------------------------------------------------------------------------
  ! Purpose: compact active-slot index of every k on this rank.
  ! Equation (D2, 5.2): slot j <= ngpw_l is +G_j, otherwise -G of
  !   j-ngpw_l. Active when |k+G|**2 <= Gcut. Slot ngpw_l+1 is dropped on
  !   the rank that owns G=0. hgk(m) = |k+G_m|**2 from k and gvec.
  !   fft_idx_k is map_grid1d_p_pw or map_grid1d_m_pw of that slot.
  ! Arguments:
  !   ngpw_l_in          intent(in)  local half-sphere count
  !   gvec(3, ngpw_l)    intent(in)  wavefunction G, columns, units 2*pi/a
  !   g0_stat_in         intent(in)  this rank owns G=0
  !   map_p(ngpw_l)      intent(in)  FFT index of +G
  !   map_m(ngpw_l)      intent(in)  FFT index of -G
  ! Parallelisation: each rank indexes its own G rows. ngk is the sum of
  !   ngk_l over the CP group (MPI_GlobSumI2 on active_comm).
  ! Spec section: D2, 5.2.
  !==========================================================================
  SUBROUTINE kpt_build_basis(ngpw_l_in, gvec, g0_stat_in, map_p, map_m)
    USE mympi, ONLY: MPI_GlobSumI2, MPI_GlobMaxR2s
    USE parallel_env, ONLY: ionode
    INTEGER, INTENT(IN) :: ngpw_l_in
    REAL(dp), INTENT(IN) :: gvec(3, ngpw_l_in)
    LOGICAL, INTENT(IN) :: g0_stat_in
    INTEGER, INTENT(IN) :: map_p(ngpw_l_in), map_m(ngpw_l_in)
    INTEGER :: ik, j, m
    REAL(dp) :: g(3), q(3), hg
    CHARACTER(LEN=24) :: token

    IF (g0_stat_in) THEN
      IF (DOT_PRODUCT(gvec(:, 1), gvec(:, 1)) > 1.0e-8_dp) THEN
        WRITE(6, '(A)') 'KPOINTS: G=0 is not local index 1 on the owning rank'
        STOP
      END IF
    END IF

    ALLOCATE(ngk_l(nkpt), ngk(nkpt))
    ngk_l = 0
    DO ik = 1, nkpt
      m = 0
      DO j = 1, 2*ngpw_l_in
        IF (j == ngpw_l_in + 1 .AND. g0_stat_in) CYCLE
        IF (j <= ngpw_l_in) THEN
          g(1:3) = gvec(1:3, j)
        ELSE
          g(1:3) = -gvec(1:3, j - ngpw_l_in)
        END IF
        q = xk(:, ik) + g
        IF (DOT_PRODUCT(q, q) <= gcut_pw) m = m + 1
      END DO
      ngk_l(ik) = m
    END DO
    ngkx_l = 0
    IF (nkpt > 0) ngkx_l = MAXVAL(ngk_l)
    ALLOCATE(igk(ngkx_l, nkpt), fft_idx_k(ngkx_l, nkpt), hgk(ngkx_l, nkpt))
    igk = 0
    fft_idx_k = 0
    hgk = 0.0_dp
    DO ik = 1, nkpt
      m = 0
      DO j = 1, 2*ngpw_l_in
        IF (j == ngpw_l_in + 1 .AND. g0_stat_in) CYCLE
        IF (j <= ngpw_l_in) THEN
          g(1:3) = gvec(1:3, j)
        ELSE
          g(1:3) = -gvec(1:3, j - ngpw_l_in)
        END IF
        q = xk(:, ik) + g
        hg = DOT_PRODUCT(q, q)
        IF (hg <= gcut_pw) THEN
          m = m + 1
          igk(m, ik) = j
          IF (j <= ngpw_l_in) THEN
            fft_idx_k(m, ik) = map_p(j)
          ELSE
            fft_idx_k(m, ik) = map_m(j - ngpw_l_in)
          END IF
          hgk(m, ik) = hg
        END IF
      END DO
    END DO
    ngk = ngk_l
    CALL MPI_GlobSumI2(ngk, nkpt)
    hg = kpt_padding_max()
    CALL MPI_GlobMaxR2s(hg)
    IF (ionode) THEN
      token = kpt_token(hg)
      WRITE(6, '(A)') 'K1_PADDING routine=kpt_build_basis max_abs=' // TRIM(token)
      FLUSH(6)
    END IF
  END SUBROUTINE kpt_build_basis

  !==========================================================================
  ! kpt_check_basis
  !--------------------------------------------------------------------------
  ! Purpose: scatter a distinct value through fft_idx_k and gather it back.
  ! Equation (5.3 index check): work(fft_idx_k(m)) = c(m), then
  !   c(m) = work(fft_idx_k(m)). Two active slots of one k must not share
  !   an FFT index.
  ! Arguments:
  !   ngpw_l_in, gvec, g0_stat_in, map_p, map_m  intent(in), same as
  !     kpt_build_basis. gvec is unused; it is in the interface so the
  !     check is called with the same basis description.
  !   max_fft_in  intent(in)  FFT work length. An index outside 1..max_fft
  !     is counted as a collision.
  ! Parallelisation: max_abs and the padding use MPI_GlobMaxR2s; collisions
  !   use MPI_GlobSumI2s. Only the world ionode writes.
  ! Spec section: 5.3, K1 round trip.
  !==========================================================================
  SUBROUTINE kpt_check_basis(ngpw_l_in, gvec, g0_stat_in, map_p, map_m, max_fft_in)
    USE mympi, ONLY: MPI_GlobMaxR2s, MPI_GlobSumI2s
    USE parallel_env, ONLY: ionode
    INTEGER, INTENT(IN) :: ngpw_l_in
    REAL(dp), INTENT(IN) :: gvec(3, ngpw_l_in)
    LOGICAL, INTENT(IN) :: g0_stat_in
    INTEGER, INTENT(IN) :: map_p(ngpw_l_in), map_m(ngpw_l_in)
    INTEGER, INTENT(IN) :: max_fft_in
    COMPLEX(dp), ALLOCATABLE :: work(:)
    COMPLEX(dp) :: expect
    INTEGER :: ik, m, idx, nbox, collisions
    REAL(dp) :: max_abs, pad_abs
    CHARACTER(LEN=24) :: token
    IF (SIZE(gvec, 2) /= ngpw_l_in .OR. SIZE(map_p) /= ngpw_l_in &
        .OR. SIZE(map_m) /= ngpw_l_in) THEN
      WRITE(6, '(A)') 'KPOINTS: basis array length does not match ngpw_l'
      STOP
    END IF
    ! D1: on the rank that owns G=0, +G and -G of local index 1 are one FFT point.
    IF (g0_stat_in .AND. ngpw_l_in > 0) THEN
      IF (map_p(1) /= map_m(1)) THEN
        WRITE(6, '(A)') 'KPOINTS: +G and -G FFT indices differ at local G=0'
        STOP
      END IF
    END IF

    nbox = max_fft_in
    DO ik = 1, nkpt
      DO m = 1, ngk_l(ik)
        IF (fft_idx_k(m, ik) > nbox) nbox = fft_idx_k(m, ik)
      END DO
    END DO
    IF (nbox < 1) nbox = 1
    ALLOCATE(work(nbox))
    max_abs = 0.0_dp
    collisions = 0
    DO ik = 1, nkpt
      work = (0.0_dp, 0.0_dp)
      DO m = 1, ngk_l(ik)
        idx = fft_idx_k(m, ik)
        IF (idx < 1 .OR. idx > max_fft_in) THEN
          collisions = collisions + 1
          CYCLE
        END IF
        IF (work(idx) /= (0.0_dp, 0.0_dp)) collisions = collisions + 1
        work(idx) = CMPLX(REAL(m, dp), REAL(ik, dp), dp)
      END DO
      DO m = 1, ngk_l(ik)
        idx = fft_idx_k(m, ik)
        expect = CMPLX(REAL(m, dp), REAL(ik, dp), dp)
        IF (idx < 1 .OR. idx > max_fft_in) THEN
          max_abs = MAX(max_abs, ABS(expect))
        ELSE
          max_abs = MAX(max_abs, ABS(work(idx) - expect))
        END IF
      END DO
    END DO
    DEALLOCATE(work)
    CALL MPI_GlobMaxR2s(max_abs)
    CALL MPI_GlobSumI2s(collisions)
    pad_abs = kpt_padding_max()
    CALL MPI_GlobMaxR2s(pad_abs)
    IF (ionode) THEN
      token = kpt_token(max_abs)
      WRITE(6, '(A,I0)') 'K1_ROUNDTRIP max_abs=' // TRIM(token) // ' collisions=', collisions
      token = kpt_token(pad_abs)
      WRITE(6, '(A)') 'K1_PADDING routine=kpt_check_basis max_abs=' // TRIM(token)
      FLUSH(6)
    END IF
  END SUBROUTINE kpt_check_basis

  !==========================================================================
  ! kpt_report
  !--------------------------------------------------------------------------
  ! Purpose: print the k list, weights, global ngk, and per-rank ngk_l range.
  ! Equation: none. Values were built by kpt_setup and kpt_build_basis.
  ! Arguments: none.
  ! Parallelisation: min and max of ngk_l use MPI_GlobMaxR2s on the CP
  !   group. Only the world ionode writes.
  ! Spec section: D2, D3, K1.
  !==========================================================================
  SUBROUTINE kpt_report()
    USE cell_types, ONLY: ngpw
    USE mympi, ONLY: MPI_GlobMaxR2s
    USE parallel_env, ONLY: ionode
    INTEGER :: ik, ngk_min, ngk_max
    REAL(dp) :: rval
    CHARACTER(LEN=512) :: line
    CHARACTER(LEN=24) :: token
    DO ik = 1, nkpt
      rval = REAL(ngk_l(ik), dp)
      CALL MPI_GlobMaxR2s(rval)
      ngk_max = NINT(rval)
      rval = REAL(-ngk_l(ik), dp)
      CALL MPI_GlobMaxR2s(rval)
      ngk_min = NINT(-rval)
      IF (ionode) THEN
        line = 'K1_KPT ik='
        WRITE(token, '(I0)') ik
        line = TRIM(line) // TRIM(token)
        line = TRIM(line) // ' kf_in=' // TRIM(kpt_token(xkf_in(1, ik))) // &
             ' ' // TRIM(kpt_token(xkf_in(2, ik))) // ' ' // TRIM(kpt_token(xkf_in(3, ik)))
        line = TRIM(line) // ' kf=' // TRIM(kpt_token(xkf(1, ik))) // &
             ' ' // TRIM(kpt_token(xkf(2, ik))) // ' ' // TRIM(kpt_token(xkf(3, ik)))
        line = TRIM(line) // ' k=' // TRIM(kpt_token(xk(1, ik))) // &
             ' ' // TRIM(kpt_token(xk(2, ik))) // ' ' // TRIM(kpt_token(xk(3, ik)))
        line = TRIM(line) // ' w=' // TRIM(kpt_token(wk(ik)))
        WRITE(token, '(I0)') ngk(ik)
        line = TRIM(line) // ' ngk=' // TRIM(token)
        WRITE(token, '(I0)') ngk_min
        line = TRIM(line) // ' ngk_l_min=' // TRIM(token)
        WRITE(token, '(I0)') ngk_max
        line = TRIM(line) // ' ngk_l_max=' // TRIM(token)
        WRITE(6, '(A)') TRIM(line)
      END IF
    END DO
    IF (ionode) THEN
      WRITE(token, '(I0)') ngkx_l
      line = 'K1_BASIS ngkx_l=' // TRIM(token)
      line = TRIM(line) // ' gcut=' // TRIM(kpt_token(gcut_pw))
      line = TRIM(line) // ' gcut_list=' // TRIM(kpt_token(gcut_list))
      line = TRIM(line) // ' kmax=' // TRIM(kpt_token(kmax))
      WRITE(token, '(I0)') ngpw
      line = TRIM(line) // ' ngpw=' // TRIM(token)
      WRITE(6, '(A)') TRIM(line)
      FLUSH(6)
    END IF
  END SUBROUTINE kpt_report

END MODULE kpoints
