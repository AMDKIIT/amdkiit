! Phase 4 split of system_data_types: run settings read from the YAML input
! (task, units, MD/optimizer parameters, convergence thresholds, input paths,
! restart options) and the small amount of run-level state that goes with them.
MODULE run_control
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE :: dp

  CHARACTER (LEN=80):: task_option

  TYPE :: unit_data
   CHARACTER (LEN=80) :: en      !< Energy unit
   CHARACTER (LEN=80) :: coordi  !< Co-ordinate unit
  END TYPE unit_data

  TYPE :: initialization
   CHARACTER (LEN=80) :: wfunc      !< TODO 
   CHARACTER (LEN=80) :: coordi     !<
   CHARACTER (LEN=80) :: hessian    !<
  END TYPE initialization

  TYPE :: dynamics
   INTEGER:: max_step
   REAL(KIND=DP) :: temperature, time_step
   CHARACTER (LEN=10):: thermostat
   LOGICAL :: use_sinr
  END TYPE dynamics

  TYPE :: optimization
   CHARACTER (LEN=80) ::minimizer
   INTEGER::max_step
   REAL(KIND=DP) ::g_cutoff,e_cutoff
  END TYPE  optimization

  REAL(KIND=DP) :: order,extrapolate,number,frequency

  CHARACTER (LEN=80):: coordinate_file,coordinate_unit
  CHARACTER (LEN=80)::input_filename
  CHARACTER     :: PATHOFINPUT*42,PATHOFOUTPUT*42

  TYPE(unit_data):: units
  TYPE(initialization):: init
  TYPE(dynamics):: md
  TYPE(optimization):: wf_opt
  TYPE(optimization):: geo_opt

  LOGICAL       :: print_density, &
                   tfor      ! compute ionic forces

  ! Molecular dynamics settings (MD state lives in ions_types)
  REAL(KIND=dp) :: temperature      !Temperature (in K) 
  REAL(KIND=dp) :: time_step_fs, time_step ! Time Step (in fs) 
  INTEGER       :: maxmd !maximum number of MD step
  REAL(KIND=DP) :: tau_sinr, gamma_sinr ! SINR parameters
  INTEGER       :: l_sinr, n_it, n_sy !SINR integer parameters
  LOGICAL       :: use_mts               ! from USE_MTS
  INTEGER       :: mts_timestep_factor   ! from TIMESTEP_FACTOR

  ! Kolafa wavefunction extrapolation for molecular dynamics.
  ! Absent WFN_EXTRAPOLATION, or NONE, leaves the previous-orbital guess.
  CHARACTER(LEN=16) :: wfn_extrapolation = 'NONE'
  INTEGER :: kolafa_k = 2
  LOGICAL :: kolafa_on = .FALSE.

  ! Wavefunction / geometry optimization settings and convergence flags
  LOGICAL CONVGEO,CONVWF,PRECONDITION,GOPT
  CHARACTER(LEN=20):: gminimizr
  INTEGER :: maxwopt,maxgopt,hess_unit,init_wave,init_coor,wminimizr
  REAL(KIND=dp) :: g_cutoff,wfn_convg,worder,geo_convg,gnmax

  ! Phase 4: after the minimizer converges, freeze V_POT and validate Davidson
  ! against <psi|H|psi> (Spec §8 Phase 4). Default false → old path unchanged.
  LOGICAL :: davidson_fixed_pot_test = .FALSE.

  ! Phase 5: Davidson SCF keywords (Spec §6.5). Defaults keep the minimizer path.
  TYPE :: dav_input
    CHARACTER(LEN=16) :: solver      ! 'minimize' | 'davidson'
    INTEGER :: ndim                  ! david_ndim
    INTEGER :: nbnd_extra            ! -1 = unset → max(4, ceil(0.1*nocc))
    INTEGER :: it_max                ! david_it_max
    CHARACTER(LEN=8) :: precond      ! 'safe' | 'tpa'
    REAL(KIND=dp) :: diago_thr_init
    INTEGER :: scf_max
    REAL(KIND=dp) :: scf_tol
    REAL(KIND=dp) :: mix_alpha
    INTEGER :: mix_nhist
    REAL(KIND=dp) :: mix_kerker_q0
    CHARACTER(LEN=8) :: mix_type     ! 'pulay' | 'linear'
    INTEGER :: nocc                  ! occupied count (set at band extension)
  END TYPE dav_input
  TYPE(dav_input) :: dav

  ! TASK: BANDS. Bands at fixed density.
  TYPE :: bands_input
    CHARACTER(LEN=256) :: density_file = './DENSITY.dat'
    INTEGER :: nbnd = -1                      ! bands per spin, -1 = automatic
    REAL(KIND=dp) :: diago_thr = 1.0e-8_dp    ! eigenvalue change (Ha)
    LOGICAL :: dos = .FALSE.                  ! write DOS.dat
    LOGICAL :: pdos = .FALSE.                 ! write PDOS.dat, PDOS_atoms.dat
    REAL(KIND=dp) :: dos_sigma = 0.1_dp       ! Gaussian broadening (eV)
  END TYPE bands_input
  TYPE(bands_input) :: bands
  ! OUTPUT: WRITE_DENSITY. The density file of a converged single point.
  LOGICAL :: write_density = .FALSE.
  ! Set by scf_report (scf_status): the last SCF met its convergence criterion.
  LOGICAL :: scf_converged = .FALSE.

  ! Total cell charge in units of e. Absent CHARGE means 0 and leaves the
  ! neutral electron count unchanged.
  REAL(KIND=dp) :: total_charge = 0.0_dp

  LOGICAL       :: write_restart
  INTEGER       :: restart_freq, restart_freq_sc
  REAL(KIND=DP) :: restart_maxruntime   ! seconds, 0 = disabled
  INTEGER :: restart_nfiles
  INTEGER :: restart_write_count = 0
  LOGICAL       :: read_restart         
  INTEGER       :: restart_read_slot     
  REAL(KIND=DP) :: program_start_time   ! wall clock (tm_wtime) at program start, seconds

  ! TIMING block (timing report at the end of the run)
  INTEGER :: timing_level = 1                  ! 0 off, 1 phases, 2 kernels, 3 trace
  CHARACTER(LEN=256) :: timing_file = ''       ! CSV file name, blank = none

  ! OUTPUT: STRESS. Print the stress once, after a finished task.
  LOGICAL :: stress_output = .FALSE.

CONTAINS

  ! Tasks that need the ionic forces after the electronic step.
  LOGICAL FUNCTION task_needs_forces()
    task_needs_forces = (task_option == 'GEOMETRY_OPTIMIZATION') .OR. &
         (task_option == 'MOLECULAR_DYNAMICS') .OR. &
         (task_option == 'CELL_OPTIMIZATION')
  END FUNCTION task_needs_forces

END MODULE run_control
