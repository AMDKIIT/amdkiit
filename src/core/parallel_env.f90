! Phase 4 split of system_data_types: MPI rank/size bookkeeping, CP-group
! communicators and the global print/debug switches. Values are set in
! set_environment (world) and mympi:set_cp_groups (per group); ranks here are
! 1-based like the mympi wrappers.
MODULE parallel_env
  IMPLICIT NONE

  INTEGER       :: ncpu, & !Number of CPUs
                   icpu    ! id of each CPU

  ! After set_cp_groups, ncpu/icpu describe the caller's CP group; the global_*
  ! copies keep the MPI_COMM_WORLD values.
  INTEGER :: n_cp_grps  = 1    ! number of CP groups, read from YAML (CP_GROUPS)
  INTEGER :: cp_grp             ! intra-group communicator ("allgrp")
  INTEGER :: cp_inter_grp        ! inter-group communicator
  INTEGER :: cp_grp_id           ! which group I'm in (0-based)
  INTEGER :: cp_me               ! my rank inside my group (0-based)
  LOGICAL :: cp_ionode            ! TRUE for rank 0 of my group
  INTEGER :: global_ncpu          ! true world size — set once, never touched again
  INTEGER :: global_icpu          ! true world rank (1-based) — set once, never touched again

  LOGICAL       :: ionode, & ! TRUE on world rank 0 only (not per group)
                   debug
END MODULE parallel_env
