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
  PUBLIC :: stress_total, stress_print, stress_guard, stress_pulay_weight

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

  ! Estimated Pulay correction of a fixed plane-wave set.
  ! At fixed Miller indices the effective cutoff falls as Omega**(-2/3), so
  !   dE/dOmega (constant cutoff) = dE/dOmega (fixed set) + w/Omega,
  !   w = (2/3) Ecut dE/dEcut.
  ! E falls with the cutoff, so w < 0 and the corrected pressure is higher.
  ! dE/dEcut comes from the energy rise after the outer shell of the present
  ! orbitals is removed. The shell is widened if it holds no plane wave.
  ! cell_optimize keeps w for one basis, adds w/Omega to the diagonal stress and
  ! w ln(Omega/Omega_basis) to the enthalpy, so both stay consistent.
  ! Ecut enters in Hartree (cutoff%pw is Rydberg).
  SUBROUTINE stress_pulay_weight(w)
    USE cell_types, ONLY: cutoff, gamma_point, Gcutoff, hg, ngpw_l
    USE cell_update, ONLY: cell_energy_refresh
    USE electronic_state, ONLY: etotal, nstate, orb
    USE kpoint_types, ONLY: hgk, ngk_l, nkpt, orb_k
    USE kpoints, ONLY: k_pool_owns
    USE mympi, ONLY: MPI_GlobMaxR2s
    USE parallel_env, ONLY: ionode, n_cp_grps
    USE restart_k, ONLY: k_restart_ortho
    USE wfn_initialize, ONLY: ortho_gs
    REAL(KIND=dp), INTENT(OUT) :: w
    REAL(KIND=dp), PARAMETER :: delta0 = 0.08_dp
    REAL(KIND=dp) :: delta, e_full, e_low, ecut_ha, dedcut, gcut, hmax
    INTEGER :: itry
    COMPLEX(KIND=dp), ALLOCATABLE :: orb_save(:, :), orb_k_save(:, :, :)
    INTEGER :: ig, ik, m

    e_full = etotal
    ! Largest |k+G|**2 of the basis. The removed shell must contain it.
    hmax = 0.0_dp
    IF (gamma_point) THEN
      IF (ngpw_l > 0) hmax = MAXVAL(hg(1:ngpw_l))
    ELSE
      DO ik = 1, nkpt
        IF (ngk_l(ik) > 0) hmax = MAX(hmax, MAXVAL(hgk(1:ngk_l(ik), ik)))
      END DO
    END IF
    CALL MPI_GlobMaxR2s(hmax)
    delta = delta0
    DO itry = 1, 5
      gcut = (1.0_dp - delta) * Gcutoff%pw
      IF (hmax > gcut) EXIT
      delta = delta + delta0
    END DO
    IF (gamma_point) THEN
      ALLOCATE(orb_save(ngpw_l, nstate))
      orb_save = orb(1:ngpw_l, :)
      DO ig = 1, ngpw_l
        IF (hg(ig) > gcut) orb(ig, :) = (0.0_dp, 0.0_dp)
      END DO
      CALL ortho_gs(orb)
    ELSE
      ALLOCATE(orb_k_save(SIZE(orb_k, 1), SIZE(orb_k, 2), SIZE(orb_k, 3)))
      orb_k_save = orb_k
      DO ik = 1, nkpt
        IF (n_cp_grps > 1) THEN
          IF (.NOT. k_pool_owns(ik)) CYCLE
        END IF
        DO m = 1, ngk_l(ik)
          IF (hgk(m, ik) > gcut) orb_k(m, :, ik) = (0.0_dp, 0.0_dp)
        END DO
      END DO
      CALL k_restart_ortho()
    END IF
    CALL cell_energy_refresh()
    e_low = etotal
    IF (gamma_point) THEN
      orb(1:ngpw_l, :) = orb_save
      DEALLOCATE(orb_save)
    ELSE
      orb_k = orb_k_save
      DEALLOCATE(orb_k_save)
    END IF
    CALL cell_energy_refresh()
    etotal = e_full

    ecut_ha = 0.5_dp * cutoff%pw
    dedcut = (e_full - e_low) / (delta * ecut_ha)
    w = (2.0_dp / 3.0_dp) * ecut_ha * dedcut
    IF (ionode) WRITE(6, '(A,ES12.4,A,F6.2)') '  Pulay estimate: dE/dEcut ', dedcut, &
         '  shell width / Ecut ', delta
  END SUBROUTINE stress_pulay_weight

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
