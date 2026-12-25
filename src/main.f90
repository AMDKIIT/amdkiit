PROGRAM main_dftk 
  USE kinds
  USE mympi
  USE parallel_env, ONLY: ionode
  USE run_control, ONLY: input_filename, write_restart, read_restart, TASK_OPTION, &
    write_density, timing_file, stress_output
  USE timers, ONLY: tm_start, tm_stop, TM_INIT, TM_OPTIMIZE, TM_MD, TM_BANDS, TM_FINAL
  USE timers_report, ONLY: tm_report
  USE electronic_state, ONLY: V_POT
  USE ions_types, ONLY: beta_g, beta_psi
  USE cell_types, ONLY: gamma_point
  USE set_environment
  USE init_module
  USE restart_write_mod
  USE do_opt
  USE molecular_dynamics
  USE bands_k, ONLY: bands_run
  USE density_io, ONLY: density_write
  USE cell_update, ONLY: cell_apply_run_check
  USE stress_check, ONLY: stress_run_check
  USE cell_opt_module, ONLY: cell_optimize
  USE stress_module, ONLY: stress_total, stress_print
  IMPLICIT NONE
  REAL(KIND=dp):: t_start

  !CHARACTER(80) :: arg1
       INTEGER :: len_arg1, i
  ! Retrieve the first command-line argument

  CALL GET_COMMAND_ARGUMENT(1, input_filename, len_arg1)
  !WRITE(*, *) "Length of first argument:", len_arg1,trim(input_filename),"***"
  CALL setting_env(t_start)
  CALL initialize
  CALL tm_stop(TM_INIT)
   IF (write_restart .OR. read_restart) CALL restart_gather_mapgp 
   !IF (write_restart) CALL restart_gather_mapgp 

  IF(TASK_OPTION .eq.'MOLECULAR_DYNAMICS')THEN
    CALL tm_start(TM_MD)
    CALL bomd
    CALL tm_stop(TM_MD)
  ELSE IF (TASK_OPTION == 'BANDS') THEN
    CALL tm_start(TM_BANDS)
    CALL bands_run
    CALL tm_stop(TM_BANDS)
  ELSE IF (TASK_OPTION == 'CELL_OPTIMIZATION') THEN
    CALL tm_start(TM_OPTIMIZE)
    CALL cell_optimize
    CALL tm_stop(TM_OPTIMIZE)
  ELSE
    CALL tm_start(TM_OPTIMIZE)
    CALL optimize
    CALL tm_stop(TM_OPTIMIZE)
  ENDIF
  CALL cell_apply_run_check
  CALL stress_run_check
  IF (stress_output) THEN
    IF (TASK_OPTION == 'BANDS') THEN
      IF (ionode) WRITE(6, '(A)') 'OUTPUT: STRESS needs a task that computes the energy'
      STOP
    END IF
    IF (TASK_OPTION /= 'CELL_OPTIMIZATION') THEN
      CALL stress_total
      CALL stress_print
    END IF
  END IF
  CALL tm_start(TM_FINAL)
  IF (TASK_OPTION /= 'MOLECULAR_DYNAMICS' .AND. TASK_OPTION /= 'BANDS') THEN
    IF (write_density) CALL density_write('DENSITY.dat')
  END IF
  ! beta_psi is allocated by the Gamma projections (fnl / upf_fnl) only. The k path
  ! uses beta_psi_k and never allocates it.
  ! A cell optimization that stops right after a basis rebuild has no V_POT.
  IF (ASSOCIATED(V_POT)) DEALLOCATE(V_POT)
  IF (ASSOCIATED(beta_g)) DEALLOCATE(beta_g)
  IF (gamma_point) THEN
    IF (ASSOCIATED(beta_psi)) DEALLOCATE(beta_psi)
  END IF
  ! TASK: BANDS computes no total energy.
  IF (ionode .AND. TASK_OPTION /= 'BANDS') CALL eprint
  CALL tm_stop(TM_FINAL)
  ! Timing report: needs MPI, so it comes before closing_env (MPI_Finalize).
  CALL tm_report(timing_file)
  CALL closing_env(t_start)
END PROGRAM main_dftk

!!
