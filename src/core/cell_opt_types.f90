! -----------------------------------------------------------------------------
! Cell optimization: settings and results shared by the stress, cell and
! optimizer modules.
!
! Purpose
!   One place for the input of OPTIMIZATION: CELL, the stress tensor and its
!   parts, and the switches that tell the energy routines to collect data for
!   the stress. All switches are off by default, so other tasks do not change.
!
! Conventions
!   A strain eps moves every lattice vector and atom, r -> (1 + eps) r.
!   stress(a,b) = (1/Omega) dE/d eps(a,b), in Ha/bohr**3.
!   pressure    = -(stress(1,1) + stress(2,2) + stress(3,3))/3.
!
! Plan: doc/plans/CELL_OPT_PLAN.md
! -----------------------------------------------------------------------------
MODULE cell_opt_types
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE :: dp

  REAL(KIND=dp), PARAMETER :: au2gpa = 29421.02648438959_dp   ! 1 Ha/bohr**3 in GPa

  TYPE :: cell_opt_input
    CHARACTER(LEN=16) :: dof = 'ALL'          ! ALL | VOLUME | SHAPE | AXES
    INTEGER       :: max_step = 100
    REAL(KIND=dp) :: g_cutoff = 3.0e-4_dp     ! largest force component (Ha/bohr)
    REAL(KIND=dp) :: stress_cutoff = 0.05_dp  ! largest deviation from the target (GPa)
    REAL(KIND=dp) :: pressure = 0.0_dp        ! target pressure (GPa)
    REAL(KIND=dp) :: weight = 2.0_dp          ! w of the lattice variables, 1 to 2
    REAL(KIND=dp) :: max_displacement = 0.3_dp ! largest move of one variable (bohr)
    REAL(KIND=dp) :: basis_margin = 1.10_dp   ! radial tables reach margin*Gcutoff
    INTEGER       :: max_basis = 5            ! rebuilds of the plane-wave basis
    LOGICAL       :: pulay_correction = .FALSE. ! add the estimated Pulay stress
  END TYPE cell_opt_input
  TYPE(cell_opt_input) :: cell_opt

  ! Parts of the stress, in the order they are printed.
  INTEGER, PARAMETER :: ST_KIN = 1, ST_HARTREE = 2, ST_EWALD = 3, ST_LOCAL = 4, &
                        ST_NONLOCAL = 5, ST_XC = 6, ST_NLCC = 7, ST_HFX = 8, ST_N = 8
  CHARACTER(LEN=12), PARAMETER :: st_name(ST_N) = [ CHARACTER(LEN=12) :: &
       'kinetic', 'Hartree', 'Ewald', 'local PP', 'nonlocal PP', 'XC', 'core corr.', 'exact exch.' ]

  REAL(KIND=dp) :: stress_part(3,3,ST_N) = 0.0_dp
  REAL(KIND=dp) :: stress(3,3) = 0.0_dp

  ! .TRUE. only while the stress is calculated:
  !   cal_vpot_ex then adds up xc_grad_stress and keeps V_xc,
  !   the exact exchange routines then add up their stress.
  LOGICAL :: want_stress = .FALSE.

  ! Filled by cal_vpot_ex while want_stress is true.
  ! xc_grad_stress is the GGA part of dE/d eps. xc_vrho is sum_s int V_xc,s rho_v,s.
  REAL(KIND=dp) :: xc_grad_stress(3, 3) = 0.0_dp
  REAL(KIND=dp) :: xc_vrho = 0.0_dp

  ! Radial tables reach radial_g_margin * Gcutoff. 1 keeps the historical
  ! tables of every task that does not change the cell. Cell updates and the
  ! stress check set it to cell_opt%basis_margin.
  REAL(KIND=dp) :: radial_g_margin = 1.0_dp

CONTAINS

  SUBROUTINE cell_enable_table_margin()
    radial_g_margin = cell_opt%basis_margin
  END SUBROUTINE cell_enable_table_margin



  ! Placeholder of a routine that is planned but not written yet.
  ! Remove it together with its last call.
  SUBROUTINE cell_opt_todo(name)
    USE parallel_env, ONLY: ionode
    CHARACTER(LEN=*), INTENT(IN) :: name
    IF (ionode) WRITE(6, '(3A)') 'Cell optimization: ', name, ' is not implemented yet'
    STOP
  END SUBROUTINE cell_opt_todo

END MODULE cell_opt_types
