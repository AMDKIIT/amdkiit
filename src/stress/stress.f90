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
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: stress_total, stress_print, stress_guard

CONTAINS

  !==========================================================================
  ! stress_total
  !--------------------------------------------------------------------------
  ! Purpose: fill stress_part and stress (cell_opt_types).
  ! Kinetic, Hartree, Ewald, local, nonlocal, XC, core correction and exact exchange.
  !==========================================================================
  SUBROUTINE stress_total()
    USE cell_opt_types, ONLY: stress, stress_part, want_stress, &
         ST_KIN, ST_HARTREE, ST_EWALD, ST_LOCAL, ST_NONLOCAL, ST_XC, ST_NLCC, ST_HFX, ST_N
    USE cell_types, ONLY: cell_volume, gamma_point
    USE cell_update, ONLY: cell_energy_refresh
    USE electronic_state, ONLY: hfx_scale
    USE ions_types, ONLY: any_nlcc
    USE stress_gspace, ONLY: stress_kinetic, stress_hartree, stress_ewald, stress_local
    USE stress_hfx, ONLY: stress_exchange
    USE stress_nonlocal, ONLY: stress_nl_gamma, stress_nl_k
    USE stress_xc, ONLY: stress_xc_semilocal, stress_nlcc
    USE timers, ONLY: tm_start, tm_stop, TM_STRESS
    INTEGER :: ia, ib, ip
    REAL(KIND=dp) :: st(3, 3)

    CALL stress_guard()

    CALL tm_start(TM_STRESS)
    want_stress = .TRUE.
    ! The minimizer updates the orbitals after the last density.
    CALL cell_energy_refresh()

    stress_part = 0.0_dp
    CALL stress_kinetic(st)
    stress_part(:, :, ST_KIN) = st
    CALL stress_hartree(st)
    stress_part(:, :, ST_HARTREE) = st
    CALL stress_ewald(st)
    stress_part(:, :, ST_EWALD) = st
    CALL stress_local(st)
    stress_part(:, :, ST_LOCAL) = st
    IF (gamma_point) THEN
      CALL stress_nl_gamma(st)
    ELSE
      CALL stress_nl_k(st)
    END IF
    stress_part(:, :, ST_NONLOCAL) = st
    CALL stress_xc_semilocal(st)
    stress_part(:, :, ST_XC) = st
    IF (any_nlcc) THEN
      CALL stress_nlcc(st)
      stress_part(:, :, ST_NLCC) = st
    END IF
    IF (hfx_scale > 0.0_dp) THEN
      CALL stress_exchange(st)
      stress_part(:, :, ST_HFX) = st
    END IF

    stress = 0.0_dp
    DO ip = 1, ST_N
      stress = stress + stress_part(:, :, ip)
    END DO
    stress = stress / cell_volume
    DO ip = 1, ST_N
      stress_part(:, :, ip) = stress_part(:, :, ip) / cell_volume
    END DO
    ! Symmetric strain: average the two off-diagonal derivatives.
    DO ib = 1, 3
      DO ia = ib + 1, 3
        stress(ia, ib) = 0.5_dp * (stress(ia, ib) + stress(ib, ia))
        stress(ib, ia) = stress(ia, ib)
      END DO
    END DO
    want_stress = .FALSE.
    CALL tm_stop(TM_STRESS)
  END SUBROUTINE stress_total

  SUBROUTINE stress_print()
    USE cell_opt_types, ONLY: au2gpa, stress, stress_part, st_name, ST_N
    USE parallel_env, ONLY: ionode, debug
    INTEGER :: ia, ip
    REAL(KIND=dp) :: pressure

    IF (.NOT. ionode) RETURN
    pressure = -(stress(1, 1) + stress(2, 2) + stress(3, 3)) / 3.0_dp
    WRITE(6, '(A)') 'Stress (GPa)'
    DO ia = 1, 3
      WRITE(6, '(3F16.6)') stress(ia, 1) * au2gpa, stress(ia, 2) * au2gpa, stress(ia, 3) * au2gpa
    END DO
    WRITE(6, '(A,F16.6)') 'Pressure (GPa) =', pressure * au2gpa
    IF (debug) THEN
      DO ip = 1, ST_N
        WRITE(6, '(A,A)') '  ', st_name(ip)
        DO ia = 1, 3
          WRITE(6, '(3F16.6)') stress_part(ia, 1, ip) * au2gpa, &
               stress_part(ia, 2, ip) * au2gpa, stress_part(ia, 3, ip) * au2gpa
        END DO
      END DO
    END IF
  END SUBROUTINE stress_print

  ! Stops for a charged cell, a meta-GGA, or a range-separated hybrid.
  SUBROUTINE stress_guard()
    USE electronic_state, ONLY: func_string
    USE parallel_env, ONLY: ionode
    USE run_control, ONLY: total_charge
    USE xc_f03_lib_m
    INTEGER :: n, func_id, family
    REAL(KIND=dp) :: omega, alpha, beta
    TYPE(xc_f03_func_t) :: xc_func
    TYPE(xc_f03_func_info_t) :: xc_info

    IF (ABS(total_charge) > 1.0e-12_dp) THEN
      IF (ionode) WRITE(6, '(A)') 'Stress: charged cells are not supported'
      STOP
    END IF

    DO n = 1, 3
      IF (TRIM(func_string(n)) == 'NONE') CYCLE
      func_id = xc_f03_functional_get_number(TRIM(func_string(n)))
      IF (func_id < 0) CYCLE
      CALL xc_f03_func_init(xc_func, func_id, XC_UNPOLARIZED)
      xc_info = xc_f03_func_get_info(xc_func)
      family = xc_f03_func_info_get_family(xc_info)
      IF (family == XC_FAMILY_MGGA .OR. family == XC_FAMILY_HYB_MGGA) THEN
        IF (ionode) WRITE(6, '(A,A)') 'Stress: meta-GGA is not supported: ', TRIM(func_string(n))
        CALL xc_f03_func_end(xc_func)
        STOP
      END IF
      IF (family == XC_FAMILY_HYB_GGA) THEN
        omega = 0.0_dp
        alpha = 0.0_dp
        beta = 0.0_dp
        CALL xc_f03_hyb_cam_coef(xc_func, omega, alpha, beta)
        IF (ABS(omega) > 1.0e-12_dp) THEN
          IF (ionode) WRITE(6, '(A,A)') 'Stress: range-separated hybrid is not supported: ', &
               TRIM(func_string(n))
          CALL xc_f03_func_end(xc_func)
          STOP
        END IF
      END IF
      CALL xc_f03_func_end(xc_func)
    END DO
  END SUBROUTINE stress_guard

END MODULE stress_module
