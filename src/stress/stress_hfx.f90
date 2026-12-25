! -----------------------------------------------------------------------------
! Stress of exact exchange (global hybrids), Gamma and k points.
!
! Idea
!   The energy is E_x = sum_q sum_G v(q+G) X_q(G). X_q(G) holds the squared pair
!   densities and the prefactor 1/Omega. At fixed coefficients only 1/Omega and v
!   change with the cell, so
!     dE_x/d eps(a,b) = - delta_ab E_x + sum_q sum_G (dv/d eps(a,b)) X_q(G).
!   X_q(G) is added up in the pair loop that already runs for the energy
!   (hfxaa_ab_get_ehfx, hfxab2_get_ehfx, e_hfx_k). No extra FFT is needed.
!
! Kernel
!   q+G /= 0 : dv/d eps(a,b) = v * 2 (q+G)_a (q+G)_b / |q+G|**2
!   q+G  = 0 : v(0) = -div/2 of hfx_build_coulomb_kernel. For one q point, with
!     alpha = 10/cutoff%pw and the sum over the full sphere without G = 0,
!     dv(0)/d eps(a,b) = delta_ab Omega/sqrt(pi alpha)
!        - 8 pi sum_G exp(-alpha G**2)/G**2 (alpha + 1/G**2) G_a G_b
!     The q mesh and the k list add their sums as in hfx_build_kernel_k.
!
! ACE
!   The ACE operator gives the exchange energy only through its projectors, not
!   X_q(G). One full exchange evaluation on the converged orbitals is needed.
!
! Called from: stress_total (stress).
! Plan: doc/plans/CELL_OPT_PLAN.md, section 5.
! -----------------------------------------------------------------------------
MODULE stress_hfx
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: stress_exchange, hfx_kernel_strain

CONTAINS

  ! Full exchange evaluation with want_stress = .TRUE., then the sum above.
  ! Parallelisation: pairs are shared by the CP groups, so X is summed over
  !   cp_inter_grp first, then the G sum over the CP group.
  SUBROUTINE stress_exchange(st)
    USE cell_opt_types, ONLY: want_stress
    USE cell_types, ONLY: gamma_point, g0_stat, gvec, hg, ngrho_l, twopibya2
    USE electronic_state, ONLY: dorb, ehfx, hfx_scale, nstate, use_ace
    USE hfx_k, ONLY: e_hfx_k, hfx_k_stress_take
    USE kpoint_types, ONLY: kpt_from_list, ngkx_l, nkpt
    USE mympi, ONLY: MPI_GlobSumR2
    USE cell_types, ONLY: ngpw_l
    USE total_energy, ONLY: e_hfx, hfx_copy_scgx, hfx_x_gamma_take
    REAL(KIND=dp), INTENT(OUT) :: st(3, 3)
    INTEGER :: ia, ib, ig, ig1, ik
    REAL(KIND=dp) :: dv0(3, 3), g2, v, xg
    REAL(KIND=dp) :: x0, st_nz(3, 3)
    REAL(KIND=dp), ALLOCATABLE :: xg_all(:), vreal(:), x0_list(:)
    COMPLEX(KIND=dp), ALLOCATABLE :: dorb_save(:, :), hx(:, :, :)
    LOGICAL :: ace_save, want_save

    st = 0.0_dp
    IF (hfx_scale <= 0.0_dp) RETURN

    want_save = want_stress
    want_stress = .TRUE.
    IF (gamma_point) THEN
      ! The ACE projector does not hold X(G). The full pair loop does.
      ace_save = use_ace
      use_ace = .FALSE.
      IF (ASSOCIATED(dorb)) THEN
        ALLOCATE(dorb_save(ngpw_l, nstate))
        dorb_save = dorb
      END IF
      CALL e_hfx()
      IF (ASSOCIATED(dorb)) THEN
        dorb = dorb_save
        DEALLOCATE(dorb_save)
      END IF
      use_ace = ace_save

      ALLOCATE(xg_all(ngrho_l), vreal(ngrho_l))
      CALL hfx_x_gamma_take(xg_all)
      CALL hfx_copy_scgx(ngrho_l, vreal)
      ! Every rank builds dv(0). Only the rank that owns G = 0 holds X(0).
      CALL hfx_kernel_strain(1, dv0)
      ig1 = 1
      IF (g0_stat) THEN
        DO ib = 1, 3
          DO ia = 1, 3
            st(ia, ib) = st(ia, ib) + xg_all(1) * dv0(ia, ib)
          END DO
        END DO
        ig1 = 2
      END IF
      DO ig = ig1, ngrho_l
        g2 = twopibya2 * hg(ig)
        IF (g2 <= 1.0e-16_dp) CYCLE
        v = vreal(ig)
        xg = xg_all(ig)
        DO ib = 1, 3
          DO ia = 1, 3
            ! X already holds both hemispheres, and dv is the same for -G.
            st(ia, ib) = st(ia, ib) + xg * v * 2.0_dp * gvec(ia, ig) * gvec(ib, ig) / hg(ig)
          END DO
        END DO
      END DO
      DEALLOCATE(xg_all, vreal)
      CALL MPI_GlobSumR2(st, 9)
    ELSE
      ALLOCATE(hx(ngkx_l, nstate, nkpt), x0_list(nkpt))
      CALL e_hfx_k(hx)
      DEALLOCATE(hx)
      CALL hfx_k_stress_take(st_nz, x0, x0_list)
      st = st_nz
      IF (kpt_from_list .AND. nkpt > 1) THEN
        DO ik = 1, nkpt
          CALL hfx_kernel_strain(ik, dv0)
          DO ib = 1, 3
            DO ia = 1, 3
              st(ia, ib) = st(ia, ib) + x0_list(ik) * dv0(ia, ib)
            END DO
          END DO
        END DO
      ELSE
        CALL hfx_kernel_strain(1, dv0)
        DO ib = 1, 3
          DO ia = 1, 3
            st(ia, ib) = st(ia, ib) + x0 * dv0(ia, ib)
          END DO
        END DO
      END IF
      DEALLOCATE(x0_list)
    END IF

    DO ia = 1, 3
      st(ia, ia) = st(ia, ia) - ehfx
    END DO
    want_stress = want_save
  END SUBROUTINE stress_exchange

  ! dv(0)/d eps for the mesh kernel, or for list point ik of a k list.
  ! G is in bohr**-1. The half-sphere sum is doubled, which is the full sphere.
  SUBROUTINE hfx_kernel_strain(ik, dv0)
    USE cell_types, ONLY: b_cell, cell_volume, cutoff, gamma_point, gvec, hg, &
         ngrho_l, twopibya, twopibya2
    USE constants, ONLY: pi
    USE kpoint_types, ONLY: kpt_from_list, kpt_mesh, nk_full, nkpt, qmesh, qmesh_coarse, wk, xk
    USE kpoints, ONLY: kpt_cart_to_crystal, kpt_fold_one
    USE mympi, ONLY: MPI_GlobSumR2
    INTEGER, INTENT(IN) :: ik
    REAL(KIND=dp), INTENT(OUT) :: dv0(3, 3)
    INTEGER :: ia, ib, ig, iq, j1, j2, j3, n1, n2, n3, nq
    REAL(KIND=dp) :: alpha, g2, ga, gb, ratio, term
    REAL(KIND=dp) :: qcart(3), qf(3), qf_out(3), qraw(3), gv(3)
    LOGICAL :: list_kernel

    dv0 = 0.0_dp
    alpha = 10.0_dp / cutoff%pw
    list_kernel = (.NOT. gamma_point) .AND. kpt_from_list .AND. nkpt > 1

    ! q = 0 piece, shared by Gamma, the mesh and every list point.
    DO ig = 1, ngrho_l
      IF (hg(ig) <= 1.0e-8_dp) CYCLE
      g2 = twopibya2 * hg(ig)
      term = EXP(-alpha * g2) / g2 * (alpha + 1.0_dp / g2)
      DO ib = 1, 3
        DO ia = 1, 3
          ga = twopibya * gvec(ia, ig)
          gb = twopibya * gvec(ib, ig)
          ! G and -G contribute the same G_a G_b.
          dv0(ia, ib) = dv0(ia, ib) - 16.0_dp * pi * term * ga * gb
        END DO
      END DO
    END DO

    nq = 1
    IF (.NOT. gamma_point .AND. .NOT. list_kernel) THEN
      IF (.NOT. kpt_from_list) THEN
        nq = kpt_mesh(1) * kpt_mesh(2) * kpt_mesh(3)
        IF (nq /= nk_full) THEN
          WRITE(6, '(A)') 'hfx_kernel_strain: mesh size differs from the full mesh'
          STOP
        END IF
      END IF
      n1 = kpt_mesh(1)
      n2 = kpt_mesh(2)
      n3 = kpt_mesh(3)
      IF (qmesh_coarse) THEN
        n1 = qmesh(1)
        n2 = qmesh(2)
        n3 = qmesh(3)
        nq = n1 * n2 * n3
      END IF
      IF (nq > 1) THEN
        DO j3 = 0, n3 - 1
          DO j2 = 0, n2 - 1
            DO j1 = 0, n1 - 1
              qf(1) = REAL(j1, dp) / REAL(n1, dp)
              qf(2) = REAL(j2, dp) / REAL(n2, dp)
              qf(3) = REAL(j3, dp) / REAL(n3, dp)
              CALL kpt_fold_one(qf, b_cell, .TRUE., qf_out, qcart)
              IF (DOT_PRODUCT(qcart, qcart) <= 1.0e-18_dp) CYCLE
              CALL hfx_strain_q(alpha, qcart, 1.0_dp, dv0)
            END DO
          END DO
        END DO
      END IF
    END IF

    IF (list_kernel) THEN
      IF (ik < 1 .OR. ik > nkpt) THEN
        WRITE(6, '(A)') 'hfx_kernel_strain: list index is out of range'
        STOP
      END IF
      DO iq = 1, nkpt
        IF (iq == ik) CYCLE
        qraw = xk(1:3, ik) - xk(1:3, iq)
        CALL kpt_cart_to_crystal(b_cell, qraw, qf)
        CALL kpt_fold_one(qf, b_cell, .TRUE., qf_out, qcart)
        ratio = wk(iq) / wk(ik)
        CALL hfx_strain_q(alpha, qcart, ratio, dv0)
      END DO
    END IF

    CALL MPI_GlobSumR2(dv0, 9)
    ! Integral term of the G=0 correction. alpha does not depend on the cell.
    IF (list_kernel) THEN
      term = cell_volume / SQRT(pi * alpha) / wk(ik)
    ELSE
      term = REAL(nq, dp) * cell_volume / SQRT(pi * alpha)
    END IF
    DO ia = 1, 3
      dv0(ia, ia) = dv0(ia, ia) + term
    END DO
  END SUBROUTINE hfx_kernel_strain

  ! Both hemispheres of one q /= 0, local density G vectors, weight included.
  SUBROUTINE hfx_strain_q(alpha, qcart, weight, dv0)
    USE cell_types, ONLY: g0_stat, gvec, ngrho_l, twopibya, twopibya2
    USE constants, ONLY: pi
    REAL(KIND=dp), INTENT(IN) :: alpha, qcart(3), weight
    REAL(KIND=dp), INTENT(INOUT) :: dv0(3, 3)
    INTEGER :: ia, ib, ig
    REAL(KIND=dp) :: g2, ga, gb, term
    REAL(KIND=dp) :: gv(3)

    DO ig = 1, ngrho_l
      IF (g0_stat .AND. ig == 1) THEN
        gv = qcart
        g2 = twopibya2 * DOT_PRODUCT(gv, gv)
        term = weight * EXP(-alpha * g2) / g2 * (alpha + 1.0_dp / g2)
        DO ib = 1, 3
          DO ia = 1, 3
            ga = twopibya * gv(ia)
            gb = twopibya * gv(ib)
            dv0(ia, ib) = dv0(ia, ib) - 8.0_dp * pi * term * ga * gb
          END DO
        END DO
      ELSE
        gv = qcart + gvec(1:3, ig)
        g2 = twopibya2 * DOT_PRODUCT(gv, gv)
        term = weight * EXP(-alpha * g2) / g2 * (alpha + 1.0_dp / g2)
        DO ib = 1, 3
          DO ia = 1, 3
            ga = twopibya * gv(ia)
            gb = twopibya * gv(ib)
            dv0(ia, ib) = dv0(ia, ib) - 8.0_dp * pi * term * ga * gb
          END DO
        END DO
        gv = qcart - gvec(1:3, ig)
        g2 = twopibya2 * DOT_PRODUCT(gv, gv)
        term = weight * EXP(-alpha * g2) / g2 * (alpha + 1.0_dp / g2)
        DO ib = 1, 3
          DO ia = 1, 3
            ga = twopibya * gv(ia)
            gb = twopibya * gv(ib)
            dv0(ia, ib) = dv0(ia, ib) - 8.0_dp * pi * term * ga * gb
          END DO
        END DO
      END IF
    END DO
  END SUBROUTINE hfx_strain_q

END MODULE stress_hfx
