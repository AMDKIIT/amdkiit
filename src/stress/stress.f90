! -----------------------------------------------------------------------------
! Total stress tensor.
!
! Purpose
!   Add up all parts of the stress for the converged orbitals, and print them.
!   This is the only stress module the rest of the program uses.
!
! Called from
!   cell_opt (opt)   after every converged SCF
!   main             once at the end of a run with OUTPUT: STRESS: true
! Plan: doc/plans/CELL_OPT_PLAN.md, section 5.
! -----------------------------------------------------------------------------
MODULE stress_module
  USE kinds, ONLY: dp
  USE cell_opt_types, ONLY: cell_opt_todo
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: stress_total, stress_print, stress_guard

CONTAINS

  !==========================================================================
  ! stress_total
  !--------------------------------------------------------------------------
  ! Purpose: fill stress_part and stress (cell_opt_types).
  ! Steps
  !   1  want_stress = .TRUE.
  !   2  density, potential and energies from the final orbitals. The minimizers
  !      update the orbitals after the last density, so this step is needed.
  !   3  stress_kinetic, _hartree, _ewald, _local, _nl_gamma or _nl_k,
  !      _xc_semilocal, _nlcc (any_nlcc), _exchange (hfx_scale > 0)
  !   4  divide by the volume, make the sum symmetric, want_stress = .FALSE.
  !==========================================================================
  SUBROUTINE stress_total()
    CALL cell_opt_todo('stress_total')
  END SUBROUTINE stress_total

  ! Prints the tensor in GPa and the pressure. The parts are printed with DEBUG.
  SUBROUTINE stress_print()
    CALL cell_opt_todo('stress_print')
  END SUBROUTINE stress_print

  ! Stops with a message for what the stress does not support: charged cells,
  ! meta-GGA and range-separated hybrids.
  SUBROUTINE stress_guard()
    CALL cell_opt_todo('stress_guard')
  END SUBROUTINE stress_guard

END MODULE stress_module
