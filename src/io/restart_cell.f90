! -----------------------------------------------------------------------------
! Restart files and output of the cell optimization.
!
! Files
!   RESTART_CELL.<slot>  lattice vectors of the present and of the basis cell,
!                        the frozen unit a_lattice, fractional coordinates,
!                        step number, and the SQNM history. The orbitals use
!                        the geometry coefficient files of the same slot.
!   CELL_OPT.xyz         trajectory in extended XYZ format, with Lattice="..."
!
! Called from: cell_opt (opt) after every step and after MAXRUNTIME, and
!   initialize (init_module) with RESTART: READ, before set_ngvectors, because
!   the plane-wave set has to be built for the basis cell.
! Plan: doc/plans/CELL_OPT_PLAN.md, section 7.
! -----------------------------------------------------------------------------
MODULE restart_cell
  USE kinds, ONLY: dp
  USE sqnm, ONLY: sqnm_state
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: restart_write_cell, restart_read_cell, write_cell_trajectory
  PUBLIC :: restart_cell_loaded, restart_take_geometry, restart_take_sqnm
  PUBLIC :: restart_take_reference, restart_k_setup

  LOGICAL, SAVE :: loaded = .FALSE.
  INTEGER, SAVE :: saved_step = 0
  INTEGER, SAVE :: saved_atoms = 0
  INTEGER, SAVE :: saved_nbasis = 1
  LOGICAL, SAVE :: saved_fresh = .FALSE.
  LOGICAL, SAVE :: saved_have_w = .FALSE.     ! Pulay weight of the basis, if used
  REAL(KIND=dp), SAVE :: saved_w = 0.0_dp
  REAL(KIND=dp), SAVE :: a_now(3, 3) = 0.0_dp
  REAL(KIND=dp), SAVE :: a_ref(3, 3) = 0.0_dp
  REAL(KIND=dp), SAVE :: b_fold(3, 3) = 0.0_dp      ! reciprocal cell that folded the k list
  REAL(KIND=dp), ALLOCATABLE, SAVE :: frac_now(:, :)
  TYPE(sqnm_state), SAVE :: saved_opt

CONTAINS

  LOGICAL FUNCTION restart_cell_loaded()
    restart_cell_loaded = loaded
  END FUNCTION restart_cell_loaded

  SUBROUTINE restart_take_geometry(istep, a, frac)
    INTEGER, INTENT(OUT) :: istep
    REAL(KIND=dp), INTENT(OUT) :: a(3, 3), frac(:, :)
    istep = saved_step
    a = a_now
    frac(:, 1:saved_atoms) = frac_now(:, 1:saved_atoms)
  END SUBROUTINE restart_take_geometry

  ! Reference cell of the scaled variables, and the basis-loop counters.
  ! a_ref is the cell at the start of the run. It is not the basis cell:
  ! after a rebuild those two differ, and the saved SQNM history uses a_ref.
  SUBROUTINE restart_take_reference(a, nbasis, fresh, have_w, w)
    REAL(KIND=dp), INTENT(OUT) :: a(3, 3), w
    INTEGER, INTENT(OUT) :: nbasis
    LOGICAL, INTENT(OUT) :: fresh, have_w
    a = a_ref
    nbasis = saved_nbasis
    fresh = saved_fresh
    have_w = saved_have_w
    w = saved_w
  END SUBROUTINE restart_take_reference

  SUBROUTINE restart_take_sqnm(opt)
    TYPE(sqnm_state), INTENT(INOUT) :: opt
    IF (.NOT. loaded) RETURN
    IF (.NOT. ALLOCATED(saved_opt%x)) RETURN
    IF (opt%n /= saved_opt%n) THEN
      WRITE(6, '(A)') 'restart_read_cell: SQNM size does not match this run'
      STOP
    END IF
    opt%nhist = saved_opt%nhist
    opt%npoint = saved_opt%npoint
    opt%alpha = saved_opt%alpha
    opt%e_old = saved_opt%e_old
    opt%gain_expected = saved_opt%gain_expected
    opt%started = saved_opt%started
    opt%x = saved_opt%x
    opt%g = saved_opt%g
    opt%x_acc = saved_opt%x_acc
    opt%g_acc = saved_opt%g_acc
    opt%step = saved_opt%step
  END SUBROUTINE restart_take_sqnm

  SUBROUTINE restart_write_cell(istep, opt, a_ref_in, nbasis, fresh, have_w, w)
    USE cell_types, ONLY: a_cell, a_lattice
    USE cell_update, ONLY: cell_basis_matrix, cell_frac_from_atco
    USE ions_types, ONLY: atom_t
    USE parallel_env, ONLY: ionode
    USE run_control, ONLY: restart_nfiles, restart_write_count
    INTEGER, INTENT(IN) :: istep, nbasis
    LOGICAL, INTENT(IN) :: fresh, have_w
    REAL(KIND=dp), INTENT(IN) :: a_ref_in(3, 3), w
    TYPE(sqnm_state), INTENT(IN) :: opt
    INTEGER :: slot, ia, iv, ih
    REAL(KIND=dp) :: a_basis(3, 3), frac(3, atom_t)
    CHARACTER(LEN=16) :: slot_str
    CHARACTER(LEN=64) :: filename

    IF (.NOT. ionode) RETURN
    IF (restart_nfiles == 0) THEN
      slot = restart_write_count + 1
    ELSE
      slot = MOD(restart_write_count, restart_nfiles) + 1
    END IF
    WRITE(slot_str, '(I0)') slot
    filename = './RESTART_CELL.' // TRIM(ADJUSTL(slot_str))
    CALL cell_basis_matrix(a_basis)
    CALL cell_frac_from_atco(frac)
    OPEN(UNIT=521, FILE=TRIM(filename), STATUS='REPLACE', FORM='FORMATTED')
    WRITE(521, '(A)') 'AMDKIIT_CELL 1'
    WRITE(521, '(I8)') istep
    WRITE(521, '(ES24.16)') a_lattice
    WRITE(521, '(3ES24.16)') a_cell
    WRITE(521, '(3ES24.16)') a_basis
    WRITE(521, '(3ES24.16)') a_ref_in
    WRITE(521, '(I8,2L4,ES24.16)') nbasis, fresh, have_w, w
    WRITE(521, '(I8)') atom_t
    DO ia = 1, atom_t
      WRITE(521, '(3ES24.16)') frac(:, ia)
    END DO
    WRITE(521, '(4I8,L4)') opt%n, opt%nhist, opt%npoint, opt%nhist_max, opt%started
    WRITE(521, '(3ES24.16)') opt%alpha, opt%e_old, opt%gain_expected
    IF (ALLOCATED(opt%x)) THEN
      DO ih = 1, opt%nhist_max + 1
        DO iv = 1, opt%n
          WRITE(521, '(2ES24.16)') opt%x(iv, ih), opt%g(iv, ih)
        END DO
      END DO
      DO iv = 1, opt%n
        WRITE(521, '(3ES24.16)') opt%x_acc(iv), opt%g_acc(iv), opt%step(iv)
      END DO
    END IF
    CLOSE(521)
  END SUBROUTINE restart_write_cell

  ! Restore the basis cell, the frozen unit and the atoms. The present cell is
  ! kept for cell_optimize, which applies it after the orbitals are read.
  SUBROUTINE restart_read_cell(istep)
    USE cell_types, ONLY: a_cell, a_lattice, b_cell, cell_volume, cutoff, gamma_point, Gcutoff, &
         nrgrids, twopibya, twopibya2, use_user_mesh, user_mesh
    USE cell_opt_types, ONLY: cell_opt
    USE cell_update, ONLY: cell_set_basis
    USE constants, ONLY: pi
    USE ions_types, ONLY: atco, atom_p_sp, atom_t, sp_t
    USE mympi, ONLY: MPI_IBcast, MPI_RBcast, MPI_RBcasts
    USE parallel_env, ONLY: cp_ionode, ionode
    USE restart_k, ONLY: k_restart_expect_cell
    USE run_control, ONLY: restart_read_slot
    USE set_cell, ONLY: get_cell_volume, set_b_cell, set_r_grids
    INTEGER, INTENT(OUT) :: istep
    INTEGER :: ia, iv, ih, n_in, ios, is, iat, flag(8)
    REAL(KIND=dp) :: a_basis(3, 3), alat, b_now(3, 3), frac(3, atom_t)
    LOGICAL :: fresh
    REAL(KIND=dp) :: alpha, e_old, gain
    CHARACTER(LEN=16) :: slot_str
    CHARACTER(LEN=64) :: filename
    CHARACTER(LEN=32) :: tag
    LOGICAL :: started
    LOGICAL :: exists

    WRITE(slot_str, '(I0)') restart_read_slot
    filename = './RESTART_CELL.' // TRIM(ADJUSTL(slot_str))
    flag = 0
    IF (cp_ionode) THEN
      INQUIRE(FILE=TRIM(filename), EXIST=exists)
      IF (.NOT. exists) THEN
        WRITE(6, '(A,A)') 'Cell restart file not found: ', TRIM(filename)
      ELSE
        flag(1) = 1
      END IF
    END IF
    CALL MPI_IBcast(flag, 8)
    IF (flag(1) == 0) STOP

    n_in = 0
    alat = 0.0_dp
    a_now = 0.0_dp
    a_basis = 0.0_dp
    a_ref = 0.0_dp
    frac = 0.0_dp
    saved_nbasis = 1
    fresh = .FALSE.
    saved_have_w = .FALSE.
    saved_w = 0.0_dp
    alpha = 0.0_dp
    e_old = 0.0_dp
    gain = 0.0_dp
    started = .FALSE.
    saved_step = 0
    IF (cp_ionode) THEN
      OPEN(UNIT=521, FILE=TRIM(filename), STATUS='OLD', FORM='FORMATTED', IOSTAT=ios)
      READ(521, '(A)', IOSTAT=ios) tag
      READ(521, *, IOSTAT=ios) saved_step
      READ(521, *, IOSTAT=ios) alat
      READ(521, *, IOSTAT=ios) a_now
      READ(521, *, IOSTAT=ios) a_basis
      READ(521, *, IOSTAT=ios) a_ref
      READ(521, *, IOSTAT=ios) saved_nbasis, fresh, saved_have_w, saved_w
      READ(521, *, IOSTAT=ios) n_in
      IF (n_in == atom_t) THEN
        DO ia = 1, atom_t
          READ(521, *, IOSTAT=ios) frac(:, ia)
        END DO
      END IF
      READ(521, *, IOSTAT=ios) flag(2), flag(3), flag(4), flag(5), started
      IF (started) THEN
        flag(6) = 1
      ELSE
        flag(6) = 0
      END IF
      READ(521, *, IOSTAT=ios) alpha, e_old, gain
      CLOSE(521)
      IF (n_in /= atom_t) flag(1) = 0
    END IF
    CALL MPI_IBcast(flag, 8)
    IF (flag(1) == 0) THEN
      IF (ionode) WRITE(6, '(A)') 'Cell restart file does not match this run'
      STOP
    END IF
    flag(7) = saved_step
    CALL MPI_IBcast(flag, 8)
    saved_step = flag(7)
    ! No step would be left to do. Stop here, before the restart file is written.
    IF (saved_step > cell_opt%max_step) THEN
      IF (ionode) WRITE(6, '(A,I0,A,I0,A)') 'Cell restart: the saved step ', saved_step, &
           ' is past OPTIMIZATION: CELL: MAX_STEPS (', cell_opt%max_step, '). Increase MAX_STEPS.'
      STOP
    END IF
    CALL MPI_RBcasts(alat, 1)
    CALL MPI_RBcast(a_now, 9)
    CALL MPI_RBcast(a_basis, 9)
    CALL MPI_RBcast(a_ref, 9)
    CALL MPI_RBcast(frac, 3 * atom_t)
    flag(8) = saved_nbasis
    flag(1) = 0
    IF (fresh) flag(1) = 1
    IF (saved_have_w) flag(1) = flag(1) + 2
    CALL MPI_IBcast(flag, 8)
    saved_nbasis = flag(8)
    saved_fresh = MOD(flag(1), 2) == 1
    saved_have_w = flag(1) >= 2
    CALL MPI_RBcasts(saved_w, 1)
    CALL MPI_RBcasts(alpha, 1)
    CALL MPI_RBcasts(e_old, 1)
    CALL MPI_RBcasts(gain, 1)

    a_lattice = alat
    twopibya = 2.0_dp * pi / a_lattice
    twopibya2 = twopibya * twopibya
    Gcutoff%pw = cutoff%pw / twopibya2
    Gcutoff%rho = cutoff%rho / twopibya2
    a_cell = a_basis
    cell_volume = get_cell_volume(a_cell)
    CALL set_b_cell(a_lattice, a_cell, b_cell)
    iat = 0
    DO is = 1, sp_t
      DO ia = 1, atom_p_sp(is)
        iat = iat + 1
        atco(1:3, ia, is) = MATMUL(a_cell, frac(:, iat))
      END DO
    END DO
    IF (use_user_mesh) THEN
      nrgrids = user_mesh
    ELSE
      CALL set_r_grids(a_cell, cutoff%rho, nrgrids)
    END IF
    CALL cell_set_basis(a_basis)
    ! The coefficient file holds k of the present cell, and the k list was
    ! folded in the first cell of the run.
    IF (.NOT. gamma_point) THEN
      CALL reciprocal_of(a_now, b_now)
      CALL k_restart_expect_cell(b_now)
      CALL reciprocal_of(a_ref, b_fold)
    END IF

    saved_atoms = atom_t
    IF (ALLOCATED(frac_now)) DEALLOCATE(frac_now)
    ALLOCATE(frac_now(3, atom_t))
    frac_now = frac
    loaded = .TRUE.
    istep = saved_step

    ! SQNM history. Read on the ionode from the same file, then broadcast.
    CALL read_sqnm_tail(filename, flag(2), flag(3), flag(4), flag(5), flag(6) /= 0, &
         alpha, e_old, gain)
    IF (ionode) WRITE(6, '(A,I6)') 'Cell restart: continuing after step ', saved_step
  END SUBROUTINE restart_read_cell

  ! k list of a restarted run: folded in the first cell of the run, so that it
  ! is the same list as before the stop, then moved to the basis cell.
  SUBROUTINE restart_k_setup()
    USE cell_types, ONLY: b_cell, Gcutoff
    USE kpoint_types, ONLY: nk_full, xk_full
    USE kpoints, ONLY: kpt_cart_to_crystal, kpt_refresh_cell, kpt_setup
    REAL(KIND=dp) :: kf(3)
    INTEGER :: ik

    CALL kpt_setup(b_fold, Gcutoff%pw, Gcutoff%rho)
    IF (ALLOCATED(xk_full)) THEN
      DO ik = 1, nk_full
        CALL kpt_cart_to_crystal(b_fold, xk_full(:, ik), kf)
        xk_full(:, ik) = MATMUL(b_cell, kf)
      END DO
    END IF
    CALL kpt_refresh_cell(b_cell, Gcutoff%rho)
  END SUBROUTINE restart_k_setup

  SUBROUTINE reciprocal_of(a, b)
    USE cell_types, ONLY: a_lattice
    USE set_cell, ONLY: set_b_cell
    REAL(KIND=dp), INTENT(IN) :: a(3, 3)
    REAL(KIND=dp), INTENT(OUT) :: b(3, 3)
    REAL(KIND=dp), POINTER :: ap(:, :), bp(:, :)
    ALLOCATE(ap(3, 3), bp(3, 3))
    ap = a
    CALL set_b_cell(a_lattice, ap, bp)
    b = bp
    DEALLOCATE(ap, bp)
  END SUBROUTINE reciprocal_of

  SUBROUTINE read_sqnm_tail(filename, n, nhist, npoint, nhist_max, started, alpha, e_old, gain)
    USE mympi, ONLY: MPI_IBcast, MPI_RBcast
    USE parallel_env, ONLY: cp_ionode
    CHARACTER(LEN=*), INTENT(IN) :: filename
    INTEGER, INTENT(IN) :: n, nhist, npoint, nhist_max
    LOGICAL, INTENT(IN) :: started
    REAL(KIND=dp), INTENT(IN) :: alpha, e_old, gain
    INTEGER :: ia, iv, ih, ios, n_in, step_in, flag(8)
    LOGICAL :: started_skip
    REAL(KIND=dp) :: alat, a_now_skip(3, 3), a_basis_skip(3, 3), a_ref_skip(3, 3), frac_skip(3)
    INTEGER :: nbasis_skip
    LOGICAL :: fresh_skip
    REAL(KIND=dp) :: alpha_skip, e_skip, g_skip
    CHARACTER(LEN=32) :: tag

    IF (n < 1) RETURN
    IF (ALLOCATED(saved_opt%x)) DEALLOCATE(saved_opt%x, saved_opt%g, saved_opt%x_acc, &
         saved_opt%g_acc, saved_opt%step)
    saved_opt%n = n
    saved_opt%nhist_max = nhist_max
    saved_opt%nhist = nhist
    saved_opt%npoint = npoint
    saved_opt%started = started
    saved_opt%alpha = alpha
    saved_opt%e_old = e_old
    saved_opt%gain_expected = gain
    ALLOCATE(saved_opt%x(n, nhist_max + 1), saved_opt%g(n, nhist_max + 1))
    ALLOCATE(saved_opt%x_acc(n), saved_opt%g_acc(n), saved_opt%step(n))
    saved_opt%x = 0.0_dp
    saved_opt%g = 0.0_dp
    saved_opt%x_acc = 0.0_dp
    saved_opt%g_acc = 0.0_dp
    saved_opt%step = 0.0_dp
    IF (cp_ionode) THEN
      OPEN(UNIT=521, FILE=TRIM(filename), STATUS='OLD', FORM='FORMATTED')
      READ(521, '(A)') tag
      READ(521, *) step_in
      READ(521, *) alat
      READ(521, *) a_now_skip
      READ(521, *) a_basis_skip
      READ(521, *) a_ref_skip
      READ(521, *) nbasis_skip, fresh_skip
      READ(521, *) n_in
      DO ia = 1, n_in
        READ(521, *) frac_skip
      END DO
      READ(521, *) flag(2), flag(3), flag(4), flag(5), started_skip
      READ(521, *) alpha_skip, e_skip, g_skip
      DO ih = 1, nhist_max + 1
        DO iv = 1, n
          READ(521, *, IOSTAT=ios) saved_opt%x(iv, ih), saved_opt%g(iv, ih)
        END DO
      END DO
      DO iv = 1, n
        READ(521, *, IOSTAT=ios) saved_opt%x_acc(iv), saved_opt%g_acc(iv), saved_opt%step(iv)
      END DO
      CLOSE(521)
    END IF
    CALL MPI_RBcast(saved_opt%x, n * (nhist_max + 1))
    CALL MPI_RBcast(saved_opt%g, n * (nhist_max + 1))
    CALL MPI_RBcast(saved_opt%x_acc, n)
    CALL MPI_RBcast(saved_opt%g_acc, n)
    CALL MPI_RBcast(saved_opt%step, n)
  END SUBROUTINE read_sqnm_tail

  SUBROUTINE write_cell_trajectory(istep)
    USE cell_types, ONLY: a_cell
    USE constants, ONLY: angs2bohr
    USE electronic_state, ONLY: etotal
    USE ions_types, ONLY: atco, atom_p_sp, atom_t, sp_t, symbol, z
    USE parallel_env, ONLY: ionode
    INTEGER, INTENT(IN) :: istep
    INTEGER :: is, ia, i
    REAL(KIND=dp) :: lat(3, 3), r(3)
    CHARACTER(LEN=8) :: status
    LOGICAL, SAVE :: started = .FALSE.

    IF (.NOT. ionode) RETURN
    lat = a_cell / angs2bohr
    status = 'REPLACE'
    IF (started) status = 'OLD'
    OPEN(UNIT=522, FILE='CELL_OPT.xyz', STATUS=TRIM(status), POSITION='APPEND', FORM='FORMATTED')
    IF (.NOT. started) THEN
      CLOSE(522)
      OPEN(UNIT=522, FILE='CELL_OPT.xyz', STATUS='REPLACE', FORM='FORMATTED')
    END IF
    WRITE(522, '(I6)') atom_t
    WRITE(522, '(A,9(ES16.8,1X),A,I6,A,ES16.8)') 'Lattice="', lat, '" step=', istep, ' energy=', etotal
    i = 0
    DO is = 1, sp_t
      DO ia = 1, atom_p_sp(is)
        i = i + 1
        r = atco(1:3, ia, is) / angs2bohr
        WRITE(522, '(A,3F16.8)') symbol(z(is)), r
      END DO
    END DO
    CLOSE(522)
    started = .TRUE.
  END SUBROUTINE write_cell_trajectory

END MODULE restart_cell
