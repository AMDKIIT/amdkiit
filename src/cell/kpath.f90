! -----------------------------------------------------------------------------
! k path for TASK: BANDS (KPOINTS: PATH).
!
! Purpose
!   Expand the vertices of a path into a k list, and give every point its
!   position on the plot axis. The list goes through the same kpt_setup as
!   KPOINTS: LIST, with equal weights that no band quantity uses.
!
! Public routines
!   kpath_expand — vertices to k list. Sets nkpt, xkf_in, wk, kpt_from_list
!   kpath_axis   — position of every k point along the path
! -----------------------------------------------------------------------------
MODULE kpath
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: kpath_expand, kpath_axis
  PUBLIC :: kpath_present, kpath_vertex, kpath_break, kpath_label

  LOGICAL :: kpath_present = .FALSE.
  ! Vertex number of a k point, 0 between vertices.
  INTEGER, ALLOCATABLE :: kpath_vertex(:)
  ! True on the first point after a break in the path.
  LOGICAL, ALLOCATABLE :: kpath_break(:)
  ! One label per vertex. Blank when LABELS is not given.
  CHARACTER(LEN=16), ALLOCATABLE :: kpath_label(:)

CONTAINS

  !==========================================================================
  ! kpath_expand
  !--------------------------------------------------------------------------
  ! Purpose: k points of a piecewise linear path.
  ! Equation: between vertex i and i+1, with N_i = nstep(i) intervals,
  !   kf(j) = kf_i + (j/N_i)*(kf_{i+1} - kf_i),  j = 0..N_i-1.
  !   N_i = 0 leaves a break: vertex i+1 starts a new piece. The N of the last
  !   vertex is not used.
  ! Arguments:
  !   nvert            intent(in)  number of vertices
  !   vert(3, nvert)   intent(in)  crystal coordinates
  !   nstep(nvert)     intent(in)  intervals to the next vertex, >= 0
  ! Parallelisation: none. Every rank builds the same list.
  !==========================================================================
  SUBROUTINE kpath_expand(nvert, vert, nstep)
    USE kpoint_types, ONLY: kpt_from_list, nkpt, wk, xkf_in
    INTEGER, INTENT(IN) :: nvert, nstep(nvert)
    REAL(dp), INTENT(IN) :: vert(3, nvert)
    INTEGER :: iv, j, ik

    nkpt = nvert
    DO iv = 1, nvert - 1
      nkpt = nkpt + MAX(nstep(iv) - 1, 0)
    END DO
    ALLOCATE(xkf_in(3, nkpt), wk(nkpt), kpath_vertex(nkpt), kpath_break(nkpt))
    wk = 1.0_dp
    kpath_vertex = 0
    kpath_break = .FALSE.
    ik = 0
    DO iv = 1, nvert
      ik = ik + 1
      xkf_in(:, ik) = vert(:, iv)
      kpath_vertex(ik) = iv
      IF (iv > 1) kpath_break(ik) = nstep(MAX(iv - 1, 1)) == 0
      IF (iv == nvert) EXIT
      DO j = 1, nstep(iv) - 1
        ik = ik + 1
        xkf_in(:, ik) = vert(:, iv) + (REAL(j, dp) / REAL(nstep(iv), dp)) &
             * (vert(:, iv + 1) - vert(:, iv))
      END DO
    END DO
    kpt_from_list = .TRUE.
    kpath_present = .TRUE.
  END SUBROUTINE kpath_expand

  !==========================================================================
  ! kpath_axis
  !--------------------------------------------------------------------------
  ! Purpose: plot coordinate of every k point.
  ! Equation: x_1 = 0, x_m = x_{m-1} + |B*(kf_m - kf_{m-1})|. Nothing is added
  !   across a break. kf is the input coordinate: the folded one jumps by a
  !   reciprocal lattice vector at the zone boundary.
  ! Arguments:
  !   b_cell(3,3)  intent(in)   reciprocal vectors, columns, units 2*pi/a
  !   x(nkpt)      intent(out)  position, units 2*pi/a
  ! Parallelisation: none.
  !==========================================================================
  SUBROUTINE kpath_axis(b_cell, x)
    USE kpoint_types, ONLY: nkpt, xkf_in
    REAL(dp), INTENT(IN) :: b_cell(3, 3)
    REAL(dp), INTENT(OUT) :: x(nkpt)
    INTEGER :: ik
    REAL(dp) :: dk(3)

    x(1) = 0.0_dp
    DO ik = 2, nkpt
      x(ik) = x(ik - 1)
      IF (kpath_break(ik)) CYCLE
      dk = MATMUL(b_cell, xkf_in(:, ik) - xkf_in(:, ik - 1))
      x(ik) = x(ik) + SQRT(DOT_PRODUCT(dk, dk))
    END DO
  END SUBROUTINE kpath_axis

END MODULE kpath
