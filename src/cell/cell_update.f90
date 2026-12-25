! -----------------------------------------------------------------------------
! Change of the simulation cell during a run.
!
! Purpose
!   Bring every quantity that depends on the lattice up to date after the
!   lattice vectors moved. No other module changes a_cell.
!
! Two kinds of update
!   cell_apply          Small step. The Miller indices (inyh) of the plane waves
!                       and the FFT mesh stay. Orbital coefficients stay valid and
!                       orthonormal, and the stress is the exact derivative of
!                       the energy.
!   cell_basis_rebuild  New set of plane waves for the present cell at the input
!                       cutoff. Done when a cell optimization has converged.
!
! Unit of length in reciprocal space
!   a_lattice, twopibya, twopibya2 and Gcutoff keep their values from the start
!   of the run. They are only a unit here, not the length of a_1. The radial
!   tables of the pseudopotentials are functions of |G|**2 and stay valid.
!
! Called from: cell_opt (opt), stress_check (stress), restart_cell (io).
! Plan: doc/plans/CELL_OPT_PLAN.md, sections 3 and 4.
! -----------------------------------------------------------------------------
MODULE cell_update
  USE kinds, ONLY: dp
  USE cell_opt_types, ONLY: cell_opt_todo
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: cell_apply, cell_basis_rebuild, cell_basis_is_valid

CONTAINS

  !==========================================================================
  ! cell_apply
  !--------------------------------------------------------------------------
  ! Purpose: set new lattice vectors and atoms, same plane-wave indices.
  ! Steps, in this order:
  !   1  a_cell, cell_volume, b_cell (set_b_cell with the frozen a_lattice)
  !   2  atco = a_cell_new * (fractional coordinates)
  !   3  gvec, hg from inyh (compute_gvec_gvec2). hg is no longer sorted.
  !   4  k points: xk = b_cell * xkf, then hgk on the unchanged igk
  !   5  form factors vps, rhos and rhoc_form at the new hg and volume
  !   6  nlp (k_ewald_shells), structure factors (exp_igrxfactor)
  !   7  projectors beta_g (nlpro / upf_nlpro) or beta_g_k (build_twnl_k)
  !   8  mark the exchange kernels as old (hfx_kernel_ready, kernel_ready)
  !   9  mark the ACE projectors as old (ace_valid, ace_k_valid)
  ! Arguments:
  !   a_new(3,3)     intent(in)  lattice vectors as columns (bohr)
  !   frac(3,natom)  intent(in)  fractional coordinates, species-major order
  ! Parallelisation: every rank does the same work on its own G vectors.
  !==========================================================================
  SUBROUTINE cell_apply(a_new, frac)
    REAL(KIND=dp), INTENT(IN) :: a_new(3,3), frac(:,:)
    CALL cell_opt_todo('cell_apply')
  END SUBROUTINE cell_apply

  !==========================================================================
  ! cell_basis_rebuild
  !--------------------------------------------------------------------------
  ! Purpose: new plane waves and FFT mesh for the present cell, and the old
  !   orbitals copied onto them.
  ! Method: coefficients are matched by Miller index. New plane waves start at
  !   zero, then the orbitals are orthonormalized.
  ! Arguments: none.
  ! Parallelisation: the new set has another distribution over the ranks, so
  !   the coefficients are gathered and distributed as in restart_write.
  !==========================================================================
  SUBROUTINE cell_basis_rebuild()
    CALL cell_opt_todo('cell_basis_rebuild')
  END SUBROUTINE cell_basis_rebuild

  !==========================================================================
  ! cell_basis_is_valid
  !--------------------------------------------------------------------------
  ! Purpose: .FALSE. if a plane wave lies beyond the radial tables, that is
  !   |G|**2 > basis_margin*Gcutoff. The caller then rebuilds the basis.
  ! Parallelisation: collective, the same answer on every rank.
  !==========================================================================
  LOGICAL FUNCTION cell_basis_is_valid()
    cell_basis_is_valid = .FALSE.
    CALL cell_opt_todo('cell_basis_is_valid')
  END FUNCTION cell_basis_is_valid

END MODULE cell_update
