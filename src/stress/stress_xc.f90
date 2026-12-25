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
  USE cell_opt_types, ONLY: cell_opt_todo
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: stress_xc_semilocal, stress_nlcc

CONTAINS

  SUBROUTINE stress_xc_semilocal(st)
    REAL(KIND=dp), INTENT(OUT) :: st(3,3)
    st = 0.0_dp
    CALL cell_opt_todo('stress_xc_semilocal')
  END SUBROUTINE stress_xc_semilocal

  SUBROUTINE stress_nlcc(st)
    REAL(KIND=dp), INTENT(OUT) :: st(3,3)
    st = 0.0_dp
    CALL cell_opt_todo('stress_nlcc')
  END SUBROUTINE stress_nlcc

END MODULE stress_xc
