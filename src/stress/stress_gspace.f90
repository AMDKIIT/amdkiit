! -----------------------------------------------------------------------------
! Stress of the terms that are sums over G vectors or ion pairs.
!
! Notation: G in bohr**-1 (twopibya*gvec). d|G|**2/d eps(a,b) = -2 G_a G_b.
!   Each routine returns dE/d eps(a,b), not divided by the volume.
!
! Called from: stress_total (stress).
! Plan: doc/plans/CELL_OPT_PLAN.md, section 5.
! -----------------------------------------------------------------------------
MODULE stress_gspace
  USE kinds, ONLY: dp
  USE cell_opt_types, ONLY: cell_opt_todo
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: stress_kinetic, stress_hartree, stress_ewald, stress_local

CONTAINS

  !==========================================================================
  ! stress_kinetic
  !--------------------------------------------------------------------------
  ! Equation: - sum_k w_k sum_n f_n sum_G |c_nk(G)|**2 (k+G)_a (k+G)_b
  !   Gamma: orb, factor 2 for the half sphere. k points: orb_k, both halves.
  ! Counterpart of e_ke and e_ke_k.
  ! Parallelisation: sum over the CP group, then over the k pools.
  !==========================================================================
  SUBROUTINE stress_kinetic(st)
    REAL(KIND=dp), INTENT(OUT) :: st(3,3)
    st = 0.0_dp
    CALL cell_opt_todo('stress_kinetic')
  END SUBROUTINE stress_kinetic

  !==========================================================================
  ! stress_hartree
  !--------------------------------------------------------------------------
  ! Equation, with rho_t = rho + rho_ion (Gaussian ions of width raggio) and
  !   the sum over the stored half sphere without G = 0:
  !   - delta_ab E_H + Omega sum_G (4 pi/G**2) G_a G_b *
  !       [ 2 |rho_t|**2 / G**2 + raggio**2 Re(conj(rho_t) rho_ion) ]
  !   The second part is the strain of the Gaussian ion charge.
  ! Counterpart of e_hartree. The ion self-energy does not depend on the cell
  !   for a neutral system.
  !==========================================================================
  SUBROUTINE stress_hartree(st)
    REAL(KIND=dp), INTENT(OUT) :: st(3,3)
    st = 0.0_dp
    CALL cell_opt_todo('stress_hartree')
  END SUBROUTINE stress_hartree

  !==========================================================================
  ! stress_ewald
  !--------------------------------------------------------------------------
  ! Equation: - sum_pairs REPAND * r_a r_b
  !   REPAND is the factor of the pair force in e_sr, r the image distance.
  ! Counterpart of e_sr, same loops and image shells.
  !==========================================================================
  SUBROUTINE stress_ewald(st)
    REAL(KIND=dp), INTENT(OUT) :: st(3,3)
    st = 0.0_dp
    CALL cell_opt_todo('stress_ewald')
  END SUBROUTINE stress_ewald

  !==========================================================================
  ! stress_local
  !--------------------------------------------------------------------------
  ! Equation: - delta_ab E_loc
  !   - 4 Omega sum_G Re[ S(G) conj(rho(G)) ] dV_loc/d|G|**2 G_a G_b
  !   with V_loc = vps, which already contains 1/Omega,
  !   over the half sphere without G = 0. dV_loc/d|G|**2 is the derivative of the
  !   same spline that gives the energy, so both agree to rounding.
  ! Works for KB (.psp) and UPF files: both fill vps.
  !==========================================================================
  SUBROUTINE stress_local(st)
    REAL(KIND=dp), INTENT(OUT) :: st(3,3)
    st = 0.0_dp
    CALL cell_opt_todo('stress_local')
  END SUBROUTINE stress_local

END MODULE stress_gspace
