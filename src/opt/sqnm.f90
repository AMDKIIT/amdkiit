! -----------------------------------------------------------------------------
! Stabilized quasi-Newton minimizer (SQNM).
!
! Purpose
!   Next point of a minimization from the energies and gradients seen so far. It
!   knows nothing about atoms or cells and does no input or output.
!
! Method
!   1  Keep the last nhist differences of positions and gradients, normalized.
!   2  Diagonalize the overlap of the position differences and drop directions
!      with small eigenvalues. These carry mostly noise of the SCF.
!   3  Diagonalize the Hessian in the remaining space. Each curvature is made
!      safe with its residual: kappa = sqrt(lambda**2 + residual**2).
!   4  Newton step inside that space, steepest descent with step alpha outside.
!   5  alpha grows if the energy fell more than predicted (gain ratio > 1) and
!      shrinks if it fell less than half of that.
!   There is no line search: one SCF per step.
!
! References
!   Schaefer et al., J. Chem. Phys. 142, 034112 (2015)
!   Gubler et al., J. Comput. Phys. X 17, 100131 (2023)
!
! Called from: cell_opt (opt).
! -----------------------------------------------------------------------------
MODULE sqnm
  USE kinds, ONLY: dp
  USE cell_opt_types, ONLY: cell_opt_todo
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: sqnm_state, sqnm_init, sqnm_step

  TYPE :: sqnm_state
    INTEGER :: n = 0                      ! number of variables
    INTEGER :: nhist_max = 10             ! longest history
    INTEGER :: nhist = 0                  ! present history
    REAL(KIND=dp) :: alpha = 0.0_dp       ! step along the gradient
    REAL(KIND=dp) :: max_move = 0.3_dp    ! largest change of one variable
    REAL(KIND=dp) :: e_old = 0.0_dp       ! energy of the last accepted point
    REAL(KIND=dp) :: gain_expected = 0.0_dp
    REAL(KIND=dp), ALLOCATABLE :: x(:,:)  ! (n, nhist_max+1) positions
    REAL(KIND=dp), ALLOCATABLE :: g(:,:)  ! (n, nhist_max+1) gradients
  END TYPE sqnm_state

CONTAINS

  ! Allocates the history and sets the first step length.
  SUBROUTINE sqnm_init(s, n, alpha0, max_move)
    TYPE(sqnm_state), INTENT(INOUT) :: s
    INTEGER, INTENT(IN) :: n
    REAL(KIND=dp), INTENT(IN) :: alpha0, max_move
    CALL cell_opt_todo('sqnm_init')
  END SUBROUTINE sqnm_init

  ! x(n): in the present point, out the next one. e, g(n): energy and gradient at x.
  ! accepted = .FALSE.: the energy rose, x is a shorter step from the old point.
  ! Parallelisation: every rank gets the same input. The caller broadcasts x from
  !   the ionode, so that rounding cannot make the cells of the ranks differ.
  SUBROUTINE sqnm_step(s, x, e, g, accepted)
    TYPE(sqnm_state), INTENT(INOUT) :: s
    REAL(KIND=dp), INTENT(INOUT) :: x(:)
    REAL(KIND=dp), INTENT(IN) :: e, g(:)
    LOGICAL, INTENT(OUT) :: accepted
    accepted = .FALSE.
    CALL cell_opt_todo('sqnm_step')
  END SUBROUTINE sqnm_step

END MODULE sqnm
