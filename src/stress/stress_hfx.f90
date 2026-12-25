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
  USE cell_opt_types, ONLY: cell_opt_todo
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: stress_exchange, hfx_kernel_strain

CONTAINS

  ! Full exchange evaluation with want_stress = .TRUE., then the sum above.
  ! Parallelisation: pairs are shared by the CP groups, so X is summed over
  !   cp_inter_grp first, then the G sum over the CP group.
  SUBROUTINE stress_exchange(st)
    REAL(KIND=dp), INTENT(OUT) :: st(3,3)
    st = 0.0_dp
    CALL cell_opt_todo('stress_exchange')
  END SUBROUTINE stress_exchange

  ! dv(0)/d eps for the mesh kernel, or for list point ik of a k list.
  SUBROUTINE hfx_kernel_strain(ik, dv0)
    INTEGER, INTENT(IN) :: ik
    REAL(KIND=dp), INTENT(OUT) :: dv0(3,3)
    dv0 = 0.0_dp
    CALL cell_opt_todo('hfx_kernel_strain')
  END SUBROUTINE hfx_kernel_strain

END MODULE stress_hfx
