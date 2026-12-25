! -----------------------------------------------------------------------------
! Optimization of the cell and the atoms together (TASK: CELL_OPTIMIZATION).
!
! Purpose
!   Minimize the enthalpy H = E + P*Omega with the external pressure P.
!
! Variables given to the minimizer (Gubler et al. 2023), A = a_cell, A0 = first
! cell, l_i = |a_i| of A0, N = number of atoms, w = WEIGHT:
!   atoms    q  = A0 * (fractional coordinates)    dH/dq  = (A A0^-1)^T dE/dx
!   lattice  A~ = w sqrt(N) A diag(1/l_i)          dH/dA~ = dH/dA diag(l_i)/(w sqrt(N))
!   dH/dA = Omega (stress + P) A^-T
!   These variables keep the curvatures of long, flat and large cells similar.
!
! Program flow
!   basis loop     at most MAX_BASIS times
!     step loop    at most MAX_STEPS times
!       SCF        electronic_step (Gamma, k points, CG, Davidson)
!       stress     stress_total
!       test       forces and stress below their limits, and SCF converged
!       next point sqnm_step, broadcast, cell_apply
!     cell_basis_rebuild; finished if the first point of the new basis passes
!     the test
!
! Called from: main, in place of optimize.
! Plan: doc/plans/CELL_OPT_PLAN.md, sections 2 to 6.
! -----------------------------------------------------------------------------
MODULE cell_opt_module
  USE kinds, ONLY: dp
  USE cell_opt_types, ONLY: cell_opt_todo
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: cell_optimize

CONTAINS

  SUBROUTINE cell_optimize()
    CALL cell_opt_todo('cell_optimize')
  END SUBROUTINE cell_optimize

  ! Atoms and cell to the variables q, A~ and their gradient.
  SUBROUTINE cell_pack(x, g)
    REAL(KIND=dp), INTENT(OUT) :: x(:), g(:)
    x = 0.0_dp
    g = 0.0_dp
    CALL cell_opt_todo('cell_pack')
  END SUBROUTINE cell_pack

  ! The variables back to lattice vectors and fractional coordinates.
  SUBROUTINE cell_unpack(x, a_new, frac)
    REAL(KIND=dp), INTENT(IN) :: x(:)
    REAL(KIND=dp), INTENT(OUT) :: a_new(3,3), frac(:,:)
    a_new = 0.0_dp
    frac = 0.0_dp
    CALL cell_opt_todo('cell_unpack')
  END SUBROUTINE cell_unpack

  ! Removes from the stress what CELL_DOF does not allow:
  !   ALL     nothing
  !   VOLUME  keeps the trace only (shape fixed)
  !   SHAPE   removes the trace (volume fixed)
  !   AXES    keeps the angles between the lattice vectors
  SUBROUTINE cell_constrain(st)
    REAL(KIND=dp), INTENT(INOUT) :: st(3,3)
    st = st
    CALL cell_opt_todo('cell_constrain')
  END SUBROUTINE cell_constrain

END MODULE cell_opt_module
