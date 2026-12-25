! -----------------------------------------------------------------------------
! Stress of the nonlocal pseudopotential, Gamma and k points.
!
! Equation, with q = k+G, p_i = <beta_i|psi> and D = wsg (KB) or hlsg (UPF):
!   E_nl = sum_k w_k sum_n f_n sum_ij D_ij conj(p_i) p_j
!   dE_nl/d eps(a,b) = - delta_ab E_nl
!       + 2 sum_k w_k sum_n f_n sum_ij D_ij Re[ conj(p_i) dp_j(a,b) ]
!   dp_j uses  dbeta/d eps(a,b) = - q_b d/dq_a [ F(|q|) Y_lm(q) ].
!   dF/dq is the derivative of the spline of nlpro / build_twnl_k. The gradient of
!   Y_lm is a central difference of compute_yL.
!
! Cost: six more projections, about six times the nonlocal energy, once per
!   geometry.
!
! Called from: stress_total (stress).
! Plan: doc/plans/CELL_OPT_PLAN.md, section 5.
! -----------------------------------------------------------------------------
MODULE stress_nonlocal
  USE kinds, ONLY: dp
  USE cell_opt_types, ONLY: cell_opt_todo
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: stress_nl_gamma, stress_nl_k

CONTAINS

  ! Gamma: real projections beta_psi, counterpart of pp_energy.
  ! Parallelisation: projections are summed over the CP group.
  SUBROUTINE stress_nl_gamma(st)
    REAL(KIND=dp), INTENT(OUT) :: st(3,3)
    st = 0.0_dp
    CALL cell_opt_todo('stress_nl_gamma')
  END SUBROUTINE stress_nl_gamma

  ! k points: complex projections of k_project, counterpart of pp_energy_k.
  ! Parallelisation: as above, then a sum over the k pools (cp_inter_grp).
  SUBROUTINE stress_nl_k(st)
    REAL(KIND=dp), INTENT(OUT) :: st(3,3)
    st = 0.0_dp
    CALL cell_opt_todo('stress_nl_k')
  END SUBROUTINE stress_nl_k

END MODULE stress_nonlocal
