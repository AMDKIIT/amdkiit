! -----------------------------------------------------------------------------
! Restart files and output of the cell optimization.
!
! Files
!   RESTART_CELL.<slot>  lattice vectors of the present and of the basis cell,
!                        the frozen unit a_lattice, fractional coordinates,
!                        step number. The orbitals use the existing coefficient
!                        files.
!   CELL_OPT.xyz         trajectory in extended XYZ format, with Lattice="..."
!
! Called from: cell_opt (opt) after every step and after MAXRUNTIME, and
!   initialize (init_module) with RESTART: READ, before set_ngvectors, because
!   the plane-wave set has to be built for the basis cell.
! Plan: doc/plans/CELL_OPT_PLAN.md, section 7.
! -----------------------------------------------------------------------------
MODULE restart_cell
  USE cell_opt_types, ONLY: cell_opt_todo
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: restart_write_cell, restart_read_cell, write_cell_trajectory

CONTAINS

  SUBROUTINE restart_write_cell(istep)
    INTEGER, INTENT(IN) :: istep
    CALL cell_opt_todo('restart_write_cell')
  END SUBROUTINE restart_write_cell

  SUBROUTINE restart_read_cell(istep)
    INTEGER, INTENT(OUT) :: istep
    istep = 0
    CALL cell_opt_todo('restart_read_cell')
  END SUBROUTINE restart_read_cell

  SUBROUTINE write_cell_trajectory(istep)
    INTEGER, INTENT(IN) :: istep
    CALL cell_opt_todo('write_cell_trajectory')
  END SUBROUTINE write_cell_trajectory

END MODULE restart_cell
