!==============================================================================
! MODULE timers
!------------------------------------------------------------------------------
! Purpose:
!   Hierarchical wall-clock timers. Every instrumented section accumulates
!   its number of calls, its inclusive time and its self time in seconds,
!   both per timer and per call path (which section called it).
!   The report (module timers_report) reduces them over the MPI ranks and
!   prints one table at the end of the run.
!
! Public routines:
!   timers_init            register all timers and reset the state (once, at start)
!   tm_start(id)       open section id
!   tm_stop(id)        close section id
!   tm_set_level(l)    verbosity level, 0..3
!   tm_get_level()     current verbosity level
!   tm_lap(id, iter)   level >= 3: print the wall time since the previous lap
!   tm_get(id,...)     read the accumulated values of one timer
!   tm_n_unbalanced()  number of start/stop mismatches repaired so far
!   tm_name(id)        label of a timer
!   tm_wtime()         wall clock in seconds (for time differences)
!   tm_node_child, tm_node_get, tm_n_lost   access to the call tree (report)
!
! Design:
!   * The clock is SYSTEM_CLOCK with a 64-bit count (wall clock, monotonic,
!     nanosecond resolution on common compilers). It is not CPU_TIME: CPU time
!     misreports threaded BLAS and MPI waiting. The module does not depend on
!     MPI, so mympi itself can be instrumented without a circular dependency.
!   * Timers have fixed integer ids (enumerators TM_*), registered once in
!     timers_init with a label and a level. There are no string
!     lookups in hot paths and every rank has the same timer list, which the
!     cross-rank min/avg/max reduction relies on.
!   * Inclusive time = whole time between start and stop. Self time = inclusive
!     time minus the inclusive time of timers started and stopped inside it
!     (found with a run-time stack). The sum of all self times is the run time.
!   * Call tree: every distinct path of open timers is one node, created the
!     first time it is entered. A timer that is called from several places
!     (apply_H, FFT, MPI wrappers) has one node under each caller, so the
!     children of a node never add up to more than the node. The totals over
!     all callers are kept per timer. Ranks may have different trees; the
!     report merges them.
!   * Level 0: everything is off. Level 1 (default): phases and the main steps
!     of one SCF/CG iteration. Level 2: kernels, FFT and MPI communication.
!     Level 3: as level 2, plus tm_lap trace lines. A timer is skipped when its
!     level is above the current level: one integer comparison. Call sites
!     therefore need no level test of their own.
!   * No barrier is ever inserted: the timers measure what each rank does.
!   * A stop that does not match the innermost open timer is repaired (the
!     timers opened above it are closed) and counted; it never aborts the run.
!   * A timer that is started again while it is still open (recursion) is
!     counted and timed once, at the outermost level.
!   * Not thread safe: call from the master thread, outside parallel regions.
!
! Adding a timer: add an enumerator (before TM_END) and one tm_register line
!   in timers_init. The report picks it up automatically.
!
! Gamma vs k: timers do not touch any physics data, so results are
!   bit-identical with timers on or off.
!==============================================================================
MODULE timers
  USE kinds, ONLY: dp
  IMPLICIT NONE

  INTEGER, PARAMETER :: tm_i8 = SELECTED_INT_KIND(18)   ! 64-bit clock counts

  ! ---------------------------------------------------------------------------
  ! Timer ids. One enumerator per instrumented section; keep the order of the
  ! groups below in step with timers_init.
  ! ---------------------------------------------------------------------------
  ENUM, BIND(C)
    ! --- run phases ---
    ENUMERATOR :: TM_TOTAL = 1
    ENUMERATOR :: TM_INIT                 ! whole initialization
    ENUMERATOR :: TM_INIT_READ
    ENUMERATOR :: TM_INIT_PSEUDO
    ENUMERATOR :: TM_INIT_GVEC
    ENUMERATOR :: TM_INIT_FFT
    ENUMERATOR :: TM_INIT_FORMFAC
    ENUMERATOR :: TM_INIT_POTENTIAL
    ENUMERATOR :: TM_INIT_PROJ
    ENUMERATOR :: TM_INIT_WFN
    ENUMERATOR :: TM_INIT_RESTART
    ENUMERATOR :: TM_OPTIMIZE             ! TASK: optimization (wavefunction or geometry)
    ENUMERATOR :: TM_GEO_UPDATE           ! geometry update (BFGS, LBFGS)
    ENUMERATOR :: TM_WFN_OPT              ! Gamma minimizer (conjugate gradient)
    ENUMERATOR :: TM_WFN_OPT_K            ! k-point minimizer
    ENUMERATOR :: TM_SCF_DAV              ! Gamma Davidson SCF
    ENUMERATOR :: TM_SCF_DAV_K            ! k-point Davidson SCF
    ENUMERATOR :: TM_MD                   ! TASK: MOLECULAR_DYNAMICS
    ENUMERATOR :: TM_MD_INIT              ! first force evaluation
    ENUMERATOR :: TM_MD_STEP              ! one MD step
    ENUMERATOR :: TM_MD_ELEC              ! electronic solve inside an MD step
    ENUMERATOR :: TM_MD_EXTRAP            ! wavefunction extrapolation
    ENUMERATOR :: TM_MD_IO                ! trajectory/energy files
    ENUMERATOR :: TM_BANDS                ! TASK: BANDS
    ENUMERATOR :: TM_BANDS_DIAG           ! band diagonalization (all k points)
    ENUMERATOR :: TM_BANDS_DOS            ! DOS / PDOS
    ENUMERATOR :: TM_STRESS               ! analytic stress
    ENUMERATOR :: TM_CELL_UPDATE          ! cell_apply / basis rebuild
    ENUMERATOR :: TM_FINAL                ! output after the run
    ! --- Gamma electronic step (minimizer, Davidson SCF, MD) ---
    ENUMERATOR :: TM_EVAL_DENSITY
    ENUMERATOR :: TM_RHOR2G
    ENUMERATOR :: TM_EVAL_POT
    ENUMERATOR :: TM_VPOT_XC
    ENUMERATOR :: TM_PP_ENERGY
    ENUMERATOR :: TM_APPLY_H
    ENUMERATOR :: TM_APPLY_H_LOCAL
    ENUMERATOR :: TM_APPLY_H_NL
    ENUMERATOR :: TM_E_TOTAL
    ENUMERATOR :: TM_E_KE
    ENUMERATOR :: TM_E_HARTREE
    ENUMERATOR :: TM_E_XC
    ENUMERATOR :: TM_E_HFX
    ENUMERATOR :: TM_HFX_PAIRS
    ENUMERATOR :: TM_ACE_BUILD
    ENUMERATOR :: TM_ACE_APPLY
    ENUMERATOR :: TM_NL_PROJ
    ENUMERATOR :: TM_FORCES
    ENUMERATOR :: TM_E_SR
    ENUMERATOR :: TM_LOCAL_PP_FORCES
    ENUMERATOR :: TM_NL_FORCES
    ENUMERATOR :: TM_PCG
    ENUMERATOR :: TM_PRECON
    ENUMERATOR :: TM_LINESR
    ENUMERATOR :: TM_ORTHO
    ENUMERATOR :: TM_RESTART_WRITE
    ! --- Davidson ---
    ENUMERATOR :: TM_DAV_SOLVER
    ENUMERATOR :: TM_DAV_ORTH
    ENUMERATOR :: TM_DAV_APPLY
    ENUMERATOR :: TM_DAV_EIGH
    ENUMERATOR :: TM_DAV_GEMM
    ENUMERATOR :: TM_DENSITY_MIX
    ! --- k-point electronic step ---
    ENUMERATOR :: TM_EVAL_DENSITY_K
    ENUMERATOR :: TM_APPLY_H_K
    ENUMERATOR :: TM_K_PROJECT
    ENUMERATOR :: TM_K_DPROJECT
    ENUMERATOR :: TM_E_TOTAL_K
    ENUMERATOR :: TM_E_KE_K
    ENUMERATOR :: TM_PP_ENERGY_K
    ENUMERATOR :: TM_E_HFX_K
    ENUMERATOR :: TM_ACE_K_BUILD
    ENUMERATOR :: TM_ACE_K_APPLY
    ENUMERATOR :: TM_K_GRADIENT
    ENUMERATOR :: TM_K_PCG
    ENUMERATOR :: TM_NL_FORCES_K
    ENUMERATOR :: TM_K_ORTHO
    ENUMERATOR :: TM_K_BAND_ENERGIES      ! empty bands and eigenvalues after the minimizer
    ENUMERATOR :: TM_HFX_EMPTY            ! exact exchange on the empty bands
    ! --- shared kernels (listed in their own block) ---
    ENUMERATOR :: TM_FFT
    ENUMERATOR :: TM_FFT_COMM
    ! --- MPI wrappers (listed in their own block, level 2) ---
    ENUMERATOR :: TM_MPI_ALLREDUCE
    ENUMERATOR :: TM_MPI_BCAST
    ENUMERATOR :: TM_MPI_ALLTOALL
    ENUMERATOR :: TM_MPI_P2P
    ENUMERATOR :: TM_MPI_ALLGATHER
    ENUMERATOR :: TM_MPI_BARRIER
    ENUMERATOR :: TM_END                  ! keep last: TM_END - 1 timers
  END ENUM

  INTEGER, PARAMETER :: tm_n = TM_END - 1          ! number of timers
  INTEGER, PARAMETER :: tm_maxstack = 64           ! deepest nesting of open timers
  INTEGER, PARAMETER :: tm_namelen = 32

  INTEGER, PARAMETER :: tm_maxnode = 4096          ! distinct call paths

  PRIVATE :: tm_register, tm_pop, tm_now, tm_dp, note_unbalanced
  ! State: private, because many modules re-export what they USE.
  PRIVATE :: t_label, t_level, t_calls, t_incl, t_self, t_maxcall, t_t0, t_nrun
  PRIVATE :: stk, stk_child, stk_node, nstk
  PRIVATE :: nd_id, nd_first, nd_next, nd_calls, nd_incl, nd_self, nnode, n_lost
  PRIVATE :: tlevel, tick_s, n_unbalanced, first_unbalanced, lap_last

  ! ---- registration table (set in timers_init) ----
  CHARACTER(LEN=tm_namelen), SAVE :: t_label(tm_n) = ''   ! label printed in the report
  INTEGER,                   SAVE :: t_level(tm_n) = 9    ! lowest level that activates it

  ! ---- accumulated values (clock ticks) ----
  INTEGER(tm_i8), SAVE :: t_calls(tm_n) = 0      ! completed calls (outermost only)
  INTEGER(tm_i8), SAVE :: t_incl(tm_n) = 0       ! inclusive ticks
  INTEGER(tm_i8), SAVE :: t_self(tm_n) = 0       ! self ticks
  INTEGER(tm_i8), SAVE :: t_maxcall(tm_n) = 0    ! longest single call, ticks
  INTEGER(tm_i8), SAVE :: t_t0(tm_n) = 0         ! tick at which the open call started
  INTEGER,        SAVE :: t_nrun(tm_n) = 0       ! >0 while open (recursion depth)

  ! ---- run-time stack of open timers ----
  INTEGER,        SAVE :: stk(tm_maxstack) = 0
  INTEGER(tm_i8), SAVE :: stk_child(tm_maxstack) = 0   ! ticks spent in closed children
  INTEGER,        SAVE :: stk_node(tm_maxstack) = 0    ! call-tree node of the open timer
  INTEGER,        SAVE :: nstk = 0

  ! ---- call tree; node 0 is the (untimed) root ----
  INTEGER,        SAVE :: nd_id(0:tm_maxnode) = 0      ! timer id
  INTEGER,        SAVE :: nd_first(0:tm_maxnode) = 0   ! first child, 0 = none
  INTEGER,        SAVE :: nd_next(0:tm_maxnode) = 0    ! next sibling, 0 = none
  INTEGER(tm_i8), SAVE :: nd_calls(0:tm_maxnode) = 0
  INTEGER(tm_i8), SAVE :: nd_incl(0:tm_maxnode) = 0    ! ticks
  INTEGER(tm_i8), SAVE :: nd_self(0:tm_maxnode) = 0    ! ticks
  INTEGER,        SAVE :: nnode = 0
  INTEGER,        SAVE :: n_lost = 0                   ! calls without a node (tree full)

  INTEGER,        SAVE :: tlevel = 1
  REAL(KIND=dp),  SAVE :: tick_s = 1.0E-9_dp     ! seconds per clock tick
  INTEGER,        SAVE :: n_unbalanced = 0
  CHARACTER(LEN=tm_namelen), SAVE :: first_unbalanced = ''
  INTEGER(tm_i8), SAVE :: lap_last(tm_n) = -1

CONTAINS

  !----------------------------------------------------------------------------
  ! Purpose : register every timer and reset the accumulators.
  ! Arguments: none.
  ! Parallelisation: local, no MPI. Call once, first thing in the program.
  !----------------------------------------------------------------------------
  SUBROUTINE timers_init()
    INTEGER(tm_i8) :: cnt, rate
    INTEGER :: nreg

    t_label = ''
    t_level = 9
    t_calls = 0; t_incl = 0; t_self = 0; t_maxcall = 0; t_t0 = 0; t_nrun = 0
    stk = 0; stk_child = 0; stk_node = 0; nstk = 0
    nd_id = 0; nd_first = 0; nd_next = 0
    nd_calls = 0; nd_incl = 0; nd_self = 0; nnode = 0; n_lost = 0
    n_unbalanced = 0; first_unbalanced = ''
    lap_last = -1

    CALL SYSTEM_CLOCK(cnt, rate)
    IF (rate > 0) tick_s = 1.0_dp / REAL(rate, dp)

    ! id, label, level
    CALL tm_register(TM_TOTAL,         'total',                       1)
    CALL tm_register(TM_INIT,          'initialization',              1)
    CALL tm_register(TM_INIT_READ,     'read_input',                  1)
    CALL tm_register(TM_INIT_PSEUDO,   'read_pseudopotentials',       1)
    CALL tm_register(TM_INIT_GVEC,     'gvectors_kpoints',            1)
    CALL tm_register(TM_INIT_FFT,      'prepare_fft',                 1)
    CALL tm_register(TM_INIT_FORMFAC,  'form_factors_structure',      1)
    CALL tm_register(TM_INIT_POTENTIAL,'initial_potential',           1)
    CALL tm_register(TM_INIT_PROJ,     'projector_setup',             1)
    CALL tm_register(TM_INIT_WFN,      'wfn_initialize',              1)
    CALL tm_register(TM_INIT_RESTART,  'restart_read',                1)
    CALL tm_register(TM_OPTIMIZE,      'optimize',                    1)
    CALL tm_register(TM_GEO_UPDATE,    'geometry_update',             1)
    CALL tm_register(TM_WFN_OPT,       'wfn_opt (Gamma CG)',          1)
    CALL tm_register(TM_WFN_OPT_K,     'wfn_opt_k (k-point CG)',      1)
    CALL tm_register(TM_SCF_DAV,       'scf_davidson',                1)
    CALL tm_register(TM_SCF_DAV_K,     'scf_davidson_k',              1)
    CALL tm_register(TM_MD,            'molecular_dynamics',          1)
    CALL tm_register(TM_MD_INIT,       'md_initial_forces',           1)
    CALL tm_register(TM_MD_STEP,       'md_step',                     1)
    CALL tm_register(TM_MD_ELEC,       'md_electronic_solve',         1)
    CALL tm_register(TM_MD_EXTRAP,     'md_wfn_extrapolation',        1)
    CALL tm_register(TM_MD_IO,         'md_output',                   1)
    CALL tm_register(TM_BANDS,         'bands_run',                   1)
    CALL tm_register(TM_BANDS_DIAG,    'bands_diagonalization',       1)
    CALL tm_register(TM_BANDS_DOS,     'dos_pdos',                    1)
    CALL tm_register(TM_STRESS,        'stress',                      1)
    CALL tm_register(TM_CELL_UPDATE,   'cell_update',                 1)
    CALL tm_register(TM_FINAL,         'finalize',                    1)

    ! Electronic step kernels (minimizer, Davidson SCF and MD).
    CALL tm_register(TM_EVAL_DENSITY,  'eval_density',                1)
    CALL tm_register(TM_RHOR2G,        'rhor2g',                      1)
    CALL tm_register(TM_EVAL_POT,      'eval_pot',                    1)
    CALL tm_register(TM_VPOT_XC,       'cal_vpot_ex (xc)',            1)
    CALL tm_register(TM_PP_ENERGY,     'pp_energy',                   1)
    CALL tm_register(TM_APPLY_H,       'apply_H',                     1)
    CALL tm_register(TM_APPLY_H_LOCAL, 'apply_h_local',               2)
    CALL tm_register(TM_APPLY_H_NL,    'apply_h_nl',                  2)
    CALL tm_register(TM_E_TOTAL,       'e_total',                     1)
    CALL tm_register(TM_E_KE,          'e_ke',                        2)
    CALL tm_register(TM_E_HARTREE,     'e_hartree',                   2)
    CALL tm_register(TM_E_XC,          'e_xc',                        2)
    CALL tm_register(TM_E_HFX,         'e_hfx (exact exchange)',      1)
    CALL tm_register(TM_HFX_PAIRS,     'hfx_pair_loop',               2)
    CALL tm_register(TM_ACE_BUILD,     'ace_build',                   1)
    CALL tm_register(TM_ACE_APPLY,     'ace_apply',                   1)
    CALL tm_register(TM_NL_PROJ,       'nl_projections (fnl)',        2)
    CALL tm_register(TM_FORCES,        'forces',                      1)
    CALL tm_register(TM_E_SR,          'e_sr',                        1)
    CALL tm_register(TM_LOCAL_PP_FORCES,'local_pp_forces',            1)
    CALL tm_register(TM_NL_FORCES,     'nl_forces',                   1)
    CALL tm_register(TM_PCG,           'pcg',                         1)
    CALL tm_register(TM_PRECON,        'precon',                      2)
    CALL tm_register(TM_LINESR,        'linesr',                      2)
    CALL tm_register(TM_ORTHO,         'ortho_gs',                    1)
    CALL tm_register(TM_RESTART_WRITE, 'restart_write',               1)

    CALL tm_register(TM_DAV_SOLVER,    'davidson_solver',             1)
    CALL tm_register(TM_DAV_ORTH,      'dav_orthogonalize',           2)
    CALL tm_register(TM_DAV_APPLY,     'dav_apply_H',                 2)
    CALL tm_register(TM_DAV_EIGH,      'dav_eigensolver',             2)
    CALL tm_register(TM_DAV_GEMM,      'dav_gemm',                    2)
    CALL tm_register(TM_DENSITY_MIX,   'density_mixing',              1)

    CALL tm_register(TM_EVAL_DENSITY_K,'eval_density_k',              1)
    CALL tm_register(TM_APPLY_H_K,     'apply_H_k',                   1)
    CALL tm_register(TM_K_PROJECT,     'k_project',                   2)
    CALL tm_register(TM_K_DPROJECT,    'k_dproject',                  2)
    CALL tm_register(TM_E_TOTAL_K,     'e_total_k',                   1)
    CALL tm_register(TM_E_KE_K,        'e_ke_k',                      2)
    CALL tm_register(TM_PP_ENERGY_K,   'pp_energy_k',                 2)
    CALL tm_register(TM_E_HFX_K,       'e_hfx_k (exact exchange)',    1)
    CALL tm_register(TM_ACE_K_BUILD,   'ace_k_build',                 1)
    CALL tm_register(TM_ACE_K_APPLY,   'ace_k_apply',                 1)
    CALL tm_register(TM_K_GRADIENT,    'k_gradient',                  1)
    CALL tm_register(TM_K_PCG,         'k_pcg',                       1)
    CALL tm_register(TM_NL_FORCES_K,   'nl_forces_k',                 1)
    CALL tm_register(TM_K_ORTHO,       'k_orthonormalize',            1)
    CALL tm_register(TM_K_BAND_ENERGIES,'k_band_energies',            1)
    CALL tm_register(TM_HFX_EMPTY,     'hfx_apply_empty',             1)

    CALL tm_register(TM_FFT,           'do_fft',                      2)
    CALL tm_register(TM_FFT_COMM,      'fft_alltoall',                2)
    CALL tm_register(TM_MPI_ALLREDUCE, 'mpi_allreduce',               2)
    CALL tm_register(TM_MPI_BCAST,     'mpi_bcast',                   2)
    CALL tm_register(TM_MPI_ALLTOALL,  'mpi_alltoall',                2)
    CALL tm_register(TM_MPI_P2P,       'mpi_send_recv',               2)
    CALL tm_register(TM_MPI_ALLGATHER, 'mpi_allgather',               2)
    CALL tm_register(TM_MPI_BARRIER,   'mpi_barrier',                 2)

    ! Consistency of the registration table (a programming error, not a user error).
    nreg = COUNT(t_level < 9)
    IF (nreg /= tm_n) THEN
      WRITE(0,'(A,I0,A,I0)') 'timers: registered ', nreg, ' of ', tm_n
    END IF
  END SUBROUTINE timers_init

  SUBROUTINE tm_register(id, label, level)
    INTEGER, INTENT(IN) :: id, level
    CHARACTER(LEN=*), INTENT(IN) :: label
    IF (id < 1 .OR. id > tm_n) RETURN
    IF (t_level(id) < 9) WRITE(0,'(2A)') 'timers: duplicate registration of ', label
    t_label(id) = label
    t_level(id) = level
  END SUBROUTINE tm_register

  !----------------------------------------------------------------------------
  ! Purpose : set / read the verbosity level (0 off, 1 phases and main steps,
  !           2 kernels and communication, 3 level 2 plus trace lines).
  ! Notes   : changing the level while timers are open is safe: tm_stop acts on
  !           what tm_start opened, not on the current level.
  !----------------------------------------------------------------------------
  SUBROUTINE tm_set_level(level)
    INTEGER, INTENT(IN) :: level
    tlevel = MAX(0, MIN(3, level))
  END SUBROUTINE tm_set_level

  INTEGER FUNCTION tm_get_level()
    tm_get_level = tlevel
  END FUNCTION tm_get_level

  FUNCTION tm_name(id) RESULT(name)
    INTEGER, INTENT(IN) :: id
    CHARACTER(LEN=tm_namelen) :: name
    name = ''
    IF (id >= 1 .AND. id <= tm_n) name = t_label(id)
  END FUNCTION tm_name

  FUNCTION tm_level_of(id) RESULT(l)
    INTEGER, INTENT(IN) :: id
    INTEGER :: l
    l = 9
    IF (id >= 1 .AND. id <= tm_n) l = t_level(id)
  END FUNCTION tm_level_of

  INTEGER FUNCTION tm_n_unbalanced()
    tm_n_unbalanced = n_unbalanced
  END FUNCTION tm_n_unbalanced

  FUNCTION tm_first_unbalanced() RESULT(name)
    CHARACTER(LEN=tm_namelen) :: name
    name = first_unbalanced
  END FUNCTION tm_first_unbalanced

  FUNCTION tm_now() RESULT(c)
    INTEGER(tm_i8) :: c
    CALL SYSTEM_CLOCK(c)
  END FUNCTION tm_now

  FUNCTION tm_dp(ticks) RESULT(s)
    INTEGER(tm_i8), INTENT(IN) :: ticks
    REAL(KIND=dp) :: s
    s = REAL(ticks, dp) * tick_s
  END FUNCTION tm_dp

  !----------------------------------------------------------------------------
  ! Purpose : wall clock in seconds since an arbitrary origin. Use differences
  !           of two calls only. Valid after timers_init, at any level.
  !----------------------------------------------------------------------------
  FUNCTION tm_wtime() RESULT(s)
    REAL(KIND=dp) :: s
    s = tm_dp(tm_now())
  END FUNCTION tm_wtime

  FUNCTION tm_resolution() RESULT(s)
    REAL(KIND=dp) :: s
    s = tick_s
  END FUNCTION tm_resolution

  !----------------------------------------------------------------------------
  ! Purpose : open timer id.
  ! Equation: t0(id) = wall clock now; the timer is pushed on the stack, with
  !           the call-tree node (node of the enclosing timer, id).
  ! Arguments: id (in) a TM_* enumerator.
  !----------------------------------------------------------------------------
  SUBROUTINE tm_start(id)
    INTEGER, INTENT(IN) :: id
    INTEGER :: up
    IF (t_level(id) > tlevel) RETURN          ! switched off at this level
    IF (t_nrun(id) > 0) THEN                  ! recursive call: time the outermost only
      t_nrun(id) = t_nrun(id) + 1
      RETURN
    END IF
    IF (nstk >= tm_maxstack) THEN
      CALL note_unbalanced(id)
      RETURN
    END IF
    up = 0
    IF (nstk > 0) up = stk_node(nstk)
    nstk = nstk + 1
    stk(nstk) = id
    IF (up == 0 .AND. nstk > 1) THEN          ! the enclosing timer has no node
      stk_node(nstk) = 0
    ELSE
      stk_node(nstk) = tm_node_child(up, id, .TRUE.)
    END IF
    stk_child(nstk) = 0
    t_nrun(id) = 1
    t_t0(id) = tm_now()
  END SUBROUTINE tm_start

  !----------------------------------------------------------------------------
  ! Purpose : close timer id and add its call to the accumulators.
  ! Equation: dt = now - t0; incl += dt; self += dt - (time of closed children);
  !           the parent on the stack receives dt as child time.
  ! Notes   : a stop for a timer that is not open is ignored (it was skipped by
  !           the level). Timers opened above id are closed first and counted
  !           as unbalanced.
  !----------------------------------------------------------------------------
  SUBROUTINE tm_stop(id)
    INTEGER, INTENT(IN) :: id
    INTEGER(tm_i8) :: now
    IF (t_nrun(id) == 0) RETURN
    IF (t_nrun(id) > 1) THEN
      t_nrun(id) = t_nrun(id) - 1
      RETURN
    END IF
    now = tm_now()
    DO WHILE (nstk > 0)
      IF (stk(nstk) == id) EXIT
      CALL note_unbalanced(stk(nstk))
      CALL tm_pop(now)
    END DO
    IF (nstk > 0) CALL tm_pop(now)
  END SUBROUTINE tm_stop

  SUBROUTINE tm_pop(now)
    INTEGER(tm_i8), INTENT(IN) :: now
    INTEGER :: id, node
    INTEGER(tm_i8) :: dt, dself
    id = stk(nstk)
    dt = now - t_t0(id)
    IF (dt < 0) dt = 0
    t_calls(id) = t_calls(id) + 1
    t_incl(id) = t_incl(id) + dt
    dself = MAX(0_tm_i8, dt - stk_child(nstk))
    t_self(id) = t_self(id) + dself
    node = stk_node(nstk)
    IF (node > 0) THEN
      nd_calls(node) = nd_calls(node) + 1
      nd_incl(node) = nd_incl(node) + dt
      nd_self(node) = nd_self(node) + dself
    ELSE
      n_lost = n_lost + 1
    END IF
    IF (dt > t_maxcall(id)) t_maxcall(id) = dt
    t_nrun(id) = 0
    nstk = nstk - 1
    IF (nstk > 0) stk_child(nstk) = stk_child(nstk) + dt
  END SUBROUTINE tm_pop

  !----------------------------------------------------------------------------
  ! Purpose : child of a call-tree node that belongs to timer id.
  ! Arguments: node (in) parent node, 0 = root; id (in) timer; create (in) add
  !            the child, with zero time, if it does not exist.
  ! Result  : node number; 0 = no such child, or the tree is full.
  !----------------------------------------------------------------------------
  FUNCTION tm_node_child(node, id, create) RESULT(c)
    INTEGER, INTENT(IN) :: node, id
    LOGICAL, INTENT(IN) :: create
    INTEGER :: c
    c = nd_first(node)
    DO WHILE (c > 0)
      IF (nd_id(c) == id) RETURN
      c = nd_next(c)
    END DO
    IF (.NOT. create .OR. nnode >= tm_maxnode) RETURN
    nnode = nnode + 1
    c = nnode
    nd_id(c) = id
    nd_next(c) = nd_first(node)
    nd_first(node) = c
  END FUNCTION tm_node_child

  !----------------------------------------------------------------------------
  ! Purpose : accumulated values of one call-tree node, in seconds; node 0
  !           (no such path on this rank) gives zeros.
  !----------------------------------------------------------------------------
  SUBROUTINE tm_node_get(node, calls, incl, self)
    INTEGER, INTENT(IN) :: node
    INTEGER(tm_i8), INTENT(OUT) :: calls
    REAL(KIND=dp), INTENT(OUT) :: incl, self
    calls = nd_calls(node)
    incl = tm_dp(nd_incl(node))
    self = tm_dp(nd_self(node))
  END SUBROUTINE tm_node_get

  INTEGER FUNCTION tm_n_lost()
    tm_n_lost = n_lost
  END FUNCTION tm_n_lost

  SUBROUTINE note_unbalanced(id)
    INTEGER, INTENT(IN) :: id
    n_unbalanced = n_unbalanced + 1
    IF (n_unbalanced == 1) first_unbalanced = t_label(id)
  END SUBROUTINE note_unbalanced

  !----------------------------------------------------------------------------
  ! Purpose : close every timer that is still open (end of run, before the
  !           report). TM_TOTAL being open is the normal case and is not an
  !           error; anything above it is counted as unbalanced.
  !----------------------------------------------------------------------------
  SUBROUTINE tm_close_all()
    INTEGER(tm_i8) :: now
    now = tm_now()
    DO WHILE (nstk > 0)
      IF (stk(nstk) /= TM_TOTAL) CALL note_unbalanced(stk(nstk))
      CALL tm_pop(now)
    END DO
  END SUBROUTINE tm_close_all

  !----------------------------------------------------------------------------
  ! Purpose : level >= 3 trace. Prints the wall time since the previous call
  !           with the same id (the first call measures from program start).
  ! Arguments: id (in) timer whose label names the trace; iter (in) counter
  !            shown in the line (SCF iteration, MD step, ...).
  ! Parallelisation: prints on world rank 1 (ionode) only.
  !----------------------------------------------------------------------------
  SUBROUTINE tm_lap(id, iter)
    USE parallel_env, ONLY: ionode
    INTEGER, INTENT(IN) :: id, iter
    INTEGER(tm_i8) :: now, ref
    IF (tlevel < 3) RETURN
    now = tm_now()
    ref = lap_last(id)
    IF (ref < 0) ref = t_t0(TM_TOTAL)
    lap_last(id) = now
    IF (ionode) WRITE(6,'(A,A,A,I8,A,F12.4,A)') ' TIMING TRACE ', TRIM(t_label(id)), &
         ' step ', iter, ' : ', tm_dp(now - ref), ' s'
  END SUBROUTINE tm_lap

  !----------------------------------------------------------------------------
  ! Purpose : read the accumulated values of one timer, in seconds.
  ! Arguments: id (in); calls (out) number of completed calls; incl, self,
  !            maxcall (out) inclusive, self and longest single call [s].
  !----------------------------------------------------------------------------
  SUBROUTINE tm_get(id, calls, incl, self, maxcall)
    INTEGER, INTENT(IN) :: id
    INTEGER(tm_i8), INTENT(OUT) :: calls
    REAL(KIND=dp), INTENT(OUT) :: incl, self, maxcall
    calls = t_calls(id)
    incl = tm_dp(t_incl(id))
    self = tm_dp(t_self(id))
    maxcall = tm_dp(t_maxcall(id))
  END SUBROUTINE tm_get

END MODULE timers
