PROGRAM main_dftk 
  USE kinds
  USE mympi
  USE parallel_env, ONLY: ionode
  USE run_control, ONLY: input_filename, write_restart, read_restart, TASK_OPTION
  USE electronic_state, ONLY: V_POT
  USE ions_types, ONLY: beta_g, beta_psi
  USE cell_types, ONLY: gamma_point
  USE set_environment
  USE init_module
  USE restart_write_mod
  USE do_opt
  USE molecular_dynamics
  IMPLICIT NONE
  REAL(KIND=dp):: t_start

  !CHARACTER(80) :: arg1
       INTEGER :: len_arg1, i
  ! Retrieve the first command-line argument

  CALL GET_COMMAND_ARGUMENT(1, input_filename, len_arg1)
  !WRITE(*, *) "Length of first argument:", len_arg1,trim(input_filename),"***"
  CALL setting_env(t_start)
  CALL initialize
   IF (write_restart .OR. read_restart) CALL restart_gather_mapgp 
   !IF (write_restart) CALL restart_gather_mapgp 

  IF(TASK_OPTION .eq.'MOLECULAR_DYNAMICS')THEN
    CALL bomd
  ELSE
    CALL optimize
  ENDIF
  ! beta_psi is allocated by the Gamma projections (fnl / upf_fnl) only. The k path
  ! uses beta_psi_k and never allocates it.
  IF (gamma_point) THEN
    DEALLOCATE(V_POT,beta_g,beta_psi)
  ELSE
    DEALLOCATE(V_POT,beta_g)
  END IF
  IF(ionode)CALL eprint
  CALL closing_env(t_start)
END PROGRAM main_dftk

!!
