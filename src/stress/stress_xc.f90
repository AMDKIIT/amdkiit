! -----------------------------------------------------------------------------
! Stress of the semilocal functional (LDA, GGA and the semilocal part of a
! global hybrid) and of the nonlinear core correction. Closed and open shell.
!
! Equations
!   rho_v is the valence density, rho_c the core density, s the spin.
!   stress_xc_semilocal:
!     delta_ab [ E_xc - sum_s int V_xc,s rho_v,s ]  +  xc_grad_stress(a,b)
!   xc_grad_stress is the GGA term, collected inside cal_vpot_ex where the
!   gradients and d f/d sigma exist:
!     - sum_s int 2 (df/dsigma_ss) d_a rho_s d_b rho_s
!     - int (df/dsigma_ud) (d_a rho_u d_b rho_d + d_a rho_d d_b rho_u)
!   stress_nlcc:
!     - delta_ab int V_xc rho_c
!     - 4 Omega sum_G Re[ conj(V_xc(G)) S(G) ] drho_c/d|G|**2 G_a G_b
!   with drho_c/d|G|**2 from the spline of rhoc_form (contains 1/Omega) and V_xc
!   averaged over the two spins, as in nlcc_forces.
!
! The low-density switch of cal_vpot_ex (gc_cutoff) is part of V_xc and of
! df/dsigma there, so the stress includes it.
!
! Called from: stress_total (stress).
! Plan: doc/plans/CELL_OPT_PLAN.md, section 5.
! -----------------------------------------------------------------------------
MODULE stress_xc
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: stress_xc_semilocal, stress_nlcc

CONTAINS

  SUBROUTINE stress_xc_semilocal(st)
    USE cell_opt_types, ONLY: xc_grad_stress, xc_vrho
    USE electronic_state, ONLY: ehfx, exc, hfx_scale
    REAL(KIND=dp), INTENT(OUT) :: st(3, 3)
    INTEGER :: ia
    REAL(KIND=dp) :: exc_sl

    ! e_total and e_total_k add ehfx into exc. The semilocal stress uses
    ! the XC energy alone; exact exchange has its own term.
    exc_sl = exc
    IF (hfx_scale > 0.0_dp) exc_sl = exc - ehfx
    st = xc_grad_stress
    DO ia = 1, 3
      st(ia, ia) = st(ia, ia) + exc_sl - xc_vrho
    END DO
  END SUBROUTINE stress_xc_semilocal

  SUBROUTINE stress_nlcc(st)
    USE cell_types, ONLY: cell_volume, g0_stat, gvec, ngrho_l, nnr1, nrgrids
    USE electronic_state, ONLY: nspin_den
    USE fft_maps, ONLY: map_grid1d_p, max_fft
    USE fft_interface, ONLY: fft_forward
    USE ions_types, ONLY: any_nlcc, atom_p_sp, eigr, sp_t, upf_nlcc_on
    USE mympi, ONLY: MPI_GlobSumR2, MPI_GlobSumR2s
    USE nlcc, ONLY: nlcc_form_deriv, rho_c_r, vxc_r
    REAL(KIND=dp), INTENT(OUT) :: st(3, 3)
    INTEGER :: ia, ib, ig, ig1, ir, is, isa
    REAL(KIND=dp) :: dV, vro, term
    REAL(KIND=dp), ALLOCATABLE :: dform(:, :)
    COMPLEX(KIND=dp) :: vc, ds
    COMPLEX(KIND=dp), ALLOCATABLE :: vxc_g(:)
    COMPLEX(KIND=dp), POINTER :: work(:)

    st = 0.0_dp
    IF (.NOT. any_nlcc) RETURN
    IF (.NOT. ALLOCATED(vxc_r) .OR. .NOT. ALLOCATED(rho_c_r)) RETURN

    dV = cell_volume / DBLE(nrgrids(1) * nrgrids(2) * nrgrids(3))
    vro = 0.0_dp
    DO ir = 1, nnr1
      IF (nspin_den == 1) THEN
        vro = vro + vxc_r(ir, 1) * rho_c_r(ir)
      ELSE
        vro = vro + 0.5_dp * (vxc_r(ir, 1) + vxc_r(ir, 2)) * rho_c_r(ir)
      END IF
    END DO
    vro = dV * vro
    CALL MPI_GlobSumR2s(vro)

    ALLOCATE(work(max_fft), vxc_g(ngrho_l), dform(sp_t, ngrho_l))
    work = (0.0_dp, 0.0_dp)
    DO ir = 1, nnr1
      IF (nspin_den == 1) THEN
        work(ir) = CMPLX(vxc_r(ir, 1), 0.0_dp, KIND=dp)
      ELSE
        work(ir) = CMPLX(0.5_dp * (vxc_r(ir, 1) + vxc_r(ir, 2)), 0.0_dp, KIND=dp)
      END IF
    END DO
    CALL fft_forward(work)
    DO ig = 1, ngrho_l
      vxc_g(ig) = work(map_grid1d_p(ig))
    END DO
    DEALLOCATE(work)
    CALL nlcc_form_deriv(dform)

    ig1 = 1
    IF (g0_stat) ig1 = 2
    DO ig = ig1, ngrho_l
      ds = (0.0_dp, 0.0_dp)
      isa = 0
      DO is = 1, sp_t
        DO ia = 1, atom_p_sp(is)
          isa = isa + 1
          IF (upf_nlcc_on(is)) ds = ds + dform(is, ig) * eigr(ig, isa)
        END DO
      END DO
      vc = CONJG(vxc_g(ig))
      term = REAL(vc * ds, dp)
      DO ib = 1, 3
        DO ia = 1, 3
          ! d hg/d eps = -2 g_a g_b, and the hemisphere factor matches the local term.
          st(ia, ib) = st(ia, ib) - 4.0_dp * cell_volume * term * gvec(ia, ig) * gvec(ib, ig)
        END DO
      END DO
    END DO
    CALL MPI_GlobSumR2(st, 9)
    DO ia = 1, 3
      st(ia, ia) = st(ia, ia) - vro
    END DO
    DEALLOCATE(vxc_g, dform)
  END SUBROUTINE stress_nlcc

END MODULE stress_xc
