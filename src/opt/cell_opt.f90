! -----------------------------------------------------------------------------
! Optimization of the cell and the atoms together (TASK: CELL_OPTIMIZATION).
!
! Purpose
!   Minimize the enthalpy H = E + P*Omega with the external pressure P.
!
! Variables given to the minimizer (Gubler et al. 2023), A = a_cell, A0 = first
! cell, l_i = |a_i| of A0, N = number of atoms, w = WEIGHT:
!   atoms    q  = A0 * (fractional coordinates)    dH/dq  = (A A0^-1)^T dE/dx
!   lattice  A~ = w sqrt(N) A diag(1/l_i)          dH/dA~ = dH/dA diag(l_i)/(w sqrt(N))
!   dH/dA = Omega (stress + P) A^-T
!   These variables keep the curvatures of long, flat and large cells similar.
!
! The printed chain rule, eq. 8, is dE~/dq = A_lat A0^-1 dE/dx. For column
! gradients the derivative is the transpose of that product, which is the
! formula used here. Eq. 9 uses the continuum stress. The stress stored by
! this program is (1/Omega) dE/d eps, which is minus that continuum stress,
! so dE/dA = Omega * stress * A^-T. Eq. 15 and eq. 16 are used as printed,
! including the factor sqrt(N).
!
! Program flow
!   basis loop   at most MAX_BASIS plane-wave sets
!     step loop  at most MAX_STEPS times
!       SCF      electronic_step (Gamma, k points, CG, Davidson)
!       stress   stress_total, and the Pulay estimate if requested
!       test     forces and stress below their limits, and SCF converged
!       next     sqnm_step, broadcast, cell_apply
!     rebuild    new plane waves at the input cutoff
!   The basis is also rebuilt when a step would leave the table margin.
!   The run is finished when the first point of a new basis is already converged.
!
! PULAY_CORRECTION: w (stress_pulay_weight) is evaluated once per basis. The
!   stress gains w/Omega and H gains w ln(Omega/Omega_basis), its integral, so
!   the minimizer still sees an exact gradient.
!
! Called from: main, in place of optimize.
! Plan: doc/plans/CELL_OPT_PLAN.md, sections 2 to 6.
! -----------------------------------------------------------------------------
MODULE cell_opt_module
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: cell_optimize

  REAL(KIND=dp), SAVE :: a0(3, 3) = 0.0_dp
  REAL(KIND=dp), SAVE :: a0_inv(3, 3) = 0.0_dp
  REAL(KIND=dp), SAVE :: len0(3) = 0.0_dp
  REAL(KIND=dp), SAVE :: lat_scale = 1.0_dp
  REAL(KIND=dp), SAVE :: vol0 = 0.0_dp
  INTEGER, SAVE :: nvar = 0

CONTAINS

  SUBROUTINE cell_optimize()
    USE cell_opt_types, ONLY: cell_opt, stress, au2gpa
    USE cell_types, ONLY: a_cell, cell_volume, gamma_point
    USE cell_update, ONLY: cell_apply, cell_basis_matrix, cell_basis_rebuild, &
         cell_note_basis, cell_rebuilt, radial_tables_rebuild
    USE do_opt, ONLY: electronic_step
    USE electronic_state, ONLY: etotal, orb, use_ace, status_ace
    USE ions_types, ONLY: atom_t, force, NA_MAX, sp_t, atco, atom_p_sp
    USE nuclear_grad, ONLY: print_coordinate
    USE mympi, ONLY: MPI_GlobSumR2, MPI_RBcast
    USE parallel_env, ONLY: ionode
    USE restart_cell, ONLY: restart_cell_loaded, restart_take_geometry, restart_take_reference, &
         restart_take_sqnm, restart_write_cell, write_cell_trajectory
    USE restart_k, ONLY: k_restart_ortho, restart_write_geo_k
    USE restart_write_mod, ONLY: maxruntime_reached, maxruntime_stop, restart_mapgp_reset, &
         restart_write_geoopt_state
    USE run_control, ONLY: read_restart, restart_freq, scf_converged, write_restart
    USE sqnm, ONLY: sqnm_state, sqnm_init, sqnm_step
    USE stress_module, ONLY: stress_pulay_weight, stress_total, stress_print
    USE wfn_initialize, ONLY: ortho_gs
    INTEGER :: istep, is, ia, iat, nbasis, istep0, last_step
    REAL(KIND=dp) :: a_new(3, 3)
    REAL(KIND=dp) :: p_au, enthalpy, fmax, smax, pressure
    REAL(KIND=dp), ALLOCATABLE :: x(:), g(:), frac(:, :), force_save(:, :, :)
    TYPE(sqnm_state) :: opt
    REAL(KIND=dp) :: a_bas(3, 3), pulay_w
    LOGICAL :: accepted, converged, checked, finished, fresh_basis, have_w
    CHARACTER(LEN=32) :: env
    INTEGER :: env_stat

    CALL radial_tables_rebuild()
    CALL cell_note_basis()
    a0 = a_cell
    CALL invert3(a0, a0_inv)
    len0(1) = SQRT(DOT_PRODUCT(a0(:, 1), a0(:, 1)))
    len0(2) = SQRT(DOT_PRODUCT(a0(:, 2), a0(:, 2)))
    len0(3) = SQRT(DOT_PRODUCT(a0(:, 3), a0(:, 3)))
    vol0 = cell_volume
    lat_scale = cell_opt%weight * SQRT(REAL(atom_t, dp))
    nvar = 3 * atom_t + 9
    p_au = cell_opt%pressure / au2gpa

    IF (use_ace) status_ace = .TRUE.

    IF (ionode) THEN
      WRITE(6, '(A)') REPEAT('*', 93)
      WRITE(6, '(A)') 'CELL OPTIMIZATION'
      WRITE(6, '(A,A)') '  CELL_DOF        ', TRIM(cell_opt%dof)
      WRITE(6, '(A,F16.6)') '  PRESSURE (GPa)  ', cell_opt%pressure
      WRITE(6, '(A,I16)') '  MAX_STEPS       ', cell_opt%max_step
      WRITE(6, '(A,ES16.6)') '  FORCE_CUTOFF    ', cell_opt%g_cutoff
      WRITE(6, '(A,F16.6)') '  STRESS_CUTOFF   ', cell_opt%stress_cutoff
      WRITE(6, '(A,F16.6)') '  WEIGHT          ', cell_opt%weight
      WRITE(6, '(A)') REPEAT('*', 93)
    END IF

    CALL GET_ENVIRONMENT_VARIABLE('AMDKIIT_CELL_GRAD_CHECK', env, STATUS=env_stat)
    checked = (env_stat == 0)
    IF (checked) THEN
      CALL cell_grad_check(p_au)
      RETURN
    END IF

    ALLOCATE(x(nvar), g(nvar), frac(3, atom_t), force_save(3, NA_MAX, sp_t))
    CALL sqnm_init(opt, nvar, 1.0_dp, cell_opt%max_displacement)
    converged = .FALSE.
    finished = .FALSE.
    fresh_basis = .FALSE.
    have_w = .FALSE.
    pulay_w = 0.0_dp
    nbasis = 1
    istep0 = 0
    last_step = 0
    IF (read_restart) THEN
      IF (.NOT. restart_cell_loaded()) THEN
        IF (ionode) WRITE(6, '(A)') 'Cell optimization: the cell restart was not read'
        STOP
      END IF
      CALL restart_take_geometry(istep0, a_new, frac)
      CALL restart_take_reference(a0, nbasis, fresh_basis, have_w, pulay_w)
      CALL invert3(a0, a0_inv)
      len0(1) = SQRT(DOT_PRODUCT(a0(:, 1), a0(:, 1)))
      len0(2) = SQRT(DOT_PRODUCT(a0(:, 2), a0(:, 2)))
      len0(3) = SQRT(DOT_PRODUCT(a0(:, 3), a0(:, 3)))
      vol0 = reference_volume(a0)
      CALL cell_apply(a_new, frac)
      IF (gamma_point) THEN
        CALL ortho_gs(orb)
      ELSE
        CALL k_restart_ortho()
      END IF
      CALL restart_take_sqnm(opt)
      ! A changed PULAY_CORRECTION changes the objective: start a new history.
      IF (have_w .NEQV. cell_opt%pulay_correction) THEN
        CALL sqnm_init(opt, nvar, 1.0_dp, cell_opt%max_displacement)
        have_w = .FALSE.
        pulay_w = 0.0_dp
      END IF
    END IF

    DO WHILE (.NOT. finished)
    DO istep = istep0, cell_opt%max_step
      CALL electronic_step(istep)
      last_step = istep
      IF (maxruntime_stop) THEN
        IF (ionode) WRITE(6, '(A)') 'Cell optimization stopped: MAXRUNTIME'
        EXIT
      END IF
      IF (.NOT. ASSOCIATED(force)) THEN
        IF (ionode) WRITE(6, '(A)') 'Cell optimization: forces were not calculated'
        STOP
      END IF
      CALL MPI_GlobSumR2(force, 3 * NA_MAX * sp_t)
      ! e_total, called by the stress, rebuilds the Ewald force and clears
      ! the local and nonlocal parts. Keep the force of the electronic step.
      force_save = force
      CALL stress_total()
      IF (cell_opt%pulay_correction) THEN
        IF (.NOT. have_w) CALL stress_pulay_weight(pulay_w)
        have_w = .TRUE.
        DO is = 1, 3
          stress(is, is) = stress(is, is) + pulay_w / cell_volume
        END DO
        IF (ionode) WRITE(6, '(A,F12.4,A)') '  Pulay pressure ', -pulay_w / cell_volume * au2gpa, ' GPa'
      END IF
      force = force_save
      CALL stress_print()
      CALL cell_pack(x, g, p_au)
      CALL print_coordinate(atco, force, NA_MAX, sp_t, atom_t, etotal, istep)

      fmax = 0.0_dp
      DO is = 1, sp_t
        DO ia = 1, atom_p_sp(is)
          fmax = MAX(fmax, MAXVAL(ABS(force(1:3, ia, is))))
        END DO
      END DO
      smax = stress_error(stress, p_au)
      pressure = -(stress(1, 1) + stress(2, 2) + stress(3, 3)) / 3.0_dp
      enthalpy = etotal + p_au * cell_volume
      IF (have_w) THEN
        CALL cell_basis_matrix(a_bas)
        enthalpy = enthalpy + pulay_w * LOG(cell_volume / reference_volume(a_bas))
      END IF
      converged = scf_converged .AND. fmax <= cell_opt%g_cutoff .AND. &
           smax * au2gpa <= cell_opt%stress_cutoff

      IF (ionode) THEN
        WRITE(6, '(A,I4,A,F16.8,A,F16.8)') 'CELL STEP ', istep, &
             '  E = ', etotal, '  H = ', enthalpy
        WRITE(6, '(A,ES12.4,A,F12.6,A,F12.6,A,F12.4)') '  max force ', fmax, &
             '  max stress ', smax * au2gpa, ' GPa  P ', pressure * au2gpa, &
             ' GPa  V ', cell_volume
        WRITE(6, '(A,3F14.6)') '  a1 ', a_cell(:, 1)
        WRITE(6, '(A,3F14.6)') '  a2 ', a_cell(:, 2)
        WRITE(6, '(A,3F14.6)') '  a3 ', a_cell(:, 3)
      END IF

      CALL write_cell_trajectory(istep)
      IF (write_restart .AND. restart_freq > 0) THEN
        IF (MOD(istep, restart_freq) == 0) &
             CALL cell_checkpoint(istep, opt, a0, nbasis, fresh_basis, have_w, pulay_w)
      END IF

      IF (converged) THEN
        IF (ionode) WRITE(6, '(A,I3)') 'CELL BASIS CONVERGED ', nbasis
        EXIT
      END IF
      fresh_basis = .FALSE.
      IF (.NOT. scf_converged) THEN
        IF (ionode) THEN
          WRITE(6, '(A)') 'CELL OPTIMIZATION STOPPED: the SCF is not converged'
          WRITE(6, '(A)') '  The forces and the stress of this step are not accurate. Increase the SCF steps.'
        END IF
        EXIT
      END IF
      IF (istep == cell_opt%max_step) THEN
        IF (ionode) WRITE(6, '(A)') 'CELL OPTIMIZATION NOT CONVERGED'
        finished = .TRUE.
        EXIT
      END IF
      IF (maxruntime_reached(istep)) THEN
        IF (write_restart) CALL cell_checkpoint(istep, opt, a0, nbasis, fresh_basis, have_w, pulay_w)
        finished = .TRUE.
        EXIT
      END IF

      CALL sqnm_step(opt, x, enthalpy, g, accepted)
      CALL MPI_RBcast(x, nvar)
      IF (.NOT. accepted .AND. ionode) THEN
        WRITE(6, '(A)') '  enthalpy rose; shorter step from the previous cell'
      END IF
      CALL cell_unpack(x, a_new, frac)
      CALL cell_enforce(a_new)
      ! cell_apply rebuilds the basis if the new cell leaves the table margin.
      CALL cell_apply(a_new, frac)
      IF (cell_rebuilt()) THEN
        nbasis = nbasis + 1
        CALL sqnm_init(opt, nvar, 1.0_dp, cell_opt%max_displacement)
        fresh_basis = .TRUE.
        have_w = .FALSE.
        pulay_w = 0.0_dp
        IF (nbasis > cell_opt%max_basis) THEN
          IF (ionode) THEN
            WRITE(6, '(A)') 'CELL OPTIMIZATION STOPPED: MAX_BASIS'
            WRITE(6, '(A)') '  The final cell is the next trial cell. Its energy was not calculated.'
          END IF
          finished = .TRUE.
          EXIT
        END IF
      END IF
      IF (gamma_point) THEN
        CALL ortho_gs(orb)
      ELSE
        CALL k_restart_ortho()
      END IF
    END DO

    IF (finished) EXIT
    IF (.NOT. converged) THEN
      finished = .TRUE.
      EXIT
    END IF
    ! The fixed-basis minimum still has the Pulay error. Rebuild and test the
    ! first point of the new basis.
    ! The first point of a new basis is already converged: the Pulay error
    ! of the previous basis did not move the minimum past the thresholds.
    IF (fresh_basis .OR. nbasis >= cell_opt%max_basis) THEN
      IF (.NOT. fresh_basis .AND. ionode) WRITE(6, '(A)') &
           'NOTE: MAX_BASIS reached. The result was not checked on a new plane-wave basis.'
      finished = .TRUE.
      EXIT
    END IF
    CALL cell_basis_rebuild()
    nbasis = nbasis + 1
    fresh_basis = .TRUE.
    have_w = .FALSE.
    pulay_w = 0.0_dp
    CALL sqnm_init(opt, nvar, 1.0_dp, cell_opt%max_displacement)
    istep0 = 0
    converged = .FALSE.
    END DO
    IF (converged .AND. ionode) WRITE(6, '(A)') 'CELL OPTIMIZATION CONVERGED'
    IF (write_restart) CALL cell_checkpoint(last_step, opt, a0, nbasis, fresh_basis, have_w, pulay_w)

    IF (ionode) THEN
      WRITE(6, '(A)') 'Final coordinates (bohr)'
      iat = 0
      DO is = 1, sp_t
        DO ia = 1, atom_p_sp(is)
          iat = iat + 1
          WRITE(6, '(I5,3F16.8)') iat, atco(1:3, ia, is)
        END DO
      END DO
    END IF
    DEALLOCATE(x, g, frac, force_save)
  END SUBROUTINE cell_optimize

  SUBROUTINE cell_checkpoint(istep, opt, a_ref, nbasis, fresh, have_w, pulay_w)
    USE cell_types, ONLY: gamma_point
    USE restart_cell, ONLY: restart_write_cell
    USE restart_k, ONLY: restart_write_geo_k
    USE restart_write_mod, ONLY: restart_mapgp_reset, restart_write_geoopt_state
    USE sqnm, ONLY: sqnm_state
    INTEGER, INTENT(IN) :: istep, nbasis
    LOGICAL, INTENT(IN) :: fresh, have_w
    REAL(KIND=dp), INTENT(IN) :: a_ref(3, 3), pulay_w
    TYPE(sqnm_state), INTENT(IN) :: opt

    CALL restart_mapgp_reset()
    CALL restart_write_mod_gather()
    CALL restart_write_cell(istep, opt, a_ref, nbasis, fresh, have_w, pulay_w)
    IF (gamma_point) THEN
      CALL restart_write_geoopt_state()
    ELSE
      CALL restart_write_geo_k()
    END IF
  END SUBROUTINE cell_checkpoint

  SUBROUTINE restart_write_mod_gather()
    USE restart_write_mod, ONLY: restart_gather_mapgp
    CALL restart_gather_mapgp()
  END SUBROUTINE restart_write_mod_gather

  ! Atoms and cell to the variables q, A~ and their gradient.
  SUBROUTINE cell_pack(x, g, p_au)
    USE cell_opt_types, ONLY: stress
    USE cell_types, ONLY: a_cell, cell_volume
    USE cell_update, ONLY: cell_frac_from_atco
    USE ions_types, ONLY: atom_t, atom_p_sp, force, sp_t
    REAL(KIND=dp), INTENT(OUT) :: x(:), g(:)
    REAL(KIND=dp), INTENT(IN) :: p_au
    REAL(KIND=dp) :: frac(3, atom_t), q(3), dedx(3), dhdq(3)
    REAL(KIND=dp) :: st(3, 3), dhda(3, 3), ainv(3, 3), map(3, 3)
    INTEGER :: is, ia, iat, ic, jc

    CALL cell_frac_from_atco(frac)
    iat = 0
    CALL invert3(a_cell, ainv)
    map = MATMUL(a_cell, a0_inv)
    DO is = 1, sp_t
      DO ia = 1, atom_p_sp(is)
        iat = iat + 1
        q = MATMUL(a0, frac(:, iat))
        dedx = -force(1:3, ia, is)
        ! Column chain rule: dH/dq = (A A0^-1)^T dE/dx.
        dhdq = MATMUL(TRANSPOSE(map), dedx)
        x(3 * (iat - 1) + 1:3 * iat) = q
        g(3 * (iat - 1) + 1:3 * iat) = dhdq
      END DO
    END DO

    ! dH/dA = Omega (stress + P I) A^-T. The constraint acts on the sum, or
    ! the pressure would push a SHAPE run along the fixed volume.
    st = stress + p_au * identity3()
    CALL cell_constrain(st)
    dhda = cell_volume * MATMUL(st, TRANSPOSE(ainv))
    CALL lattice_constrain_grad(dhda, a_cell)

    DO jc = 1, 3
      DO ic = 1, 3
        x(3 * atom_t + 3 * (jc - 1) + ic) = lat_scale * a_cell(ic, jc) / len0(jc)
        ! dH/dA~ = dH/dA diag(l_i) / (w sqrt(N))
        g(3 * atom_t + 3 * (jc - 1) + ic) = dhda(ic, jc) * len0(jc) / lat_scale
      END DO
    END DO
  END SUBROUTINE cell_pack

  ! The variables back to lattice vectors and fractional coordinates.
  SUBROUTINE cell_unpack(x, a_new, frac)
    USE ions_types, ONLY: atom_t
    REAL(KIND=dp), INTENT(IN) :: x(:)
    REAL(KIND=dp), INTENT(OUT) :: a_new(3, 3), frac(:, :)
    REAL(KIND=dp) :: q(3)
    INTEGER :: iat, ic, jc

    DO iat = 1, atom_t
      q = x(3 * (iat - 1) + 1:3 * iat)
      frac(1:3, iat) = MATMUL(a0_inv, q)
    END DO
    DO jc = 1, 3
      DO ic = 1, 3
        a_new(ic, jc) = x(3 * atom_t + 3 * (jc - 1) + ic) * len0(jc) / lat_scale
      END DO
    END DO
  END SUBROUTINE cell_unpack

  ! Removes from the stress what CELL_DOF does not allow:
  !   ALL     nothing
  !   VOLUME  keeps the trace only (shape fixed)
  !   SHAPE   removes the trace (volume fixed)
  !   AXES    keeps the angles between the lattice vectors
  SUBROUTINE cell_constrain(st)
    USE cell_opt_types, ONLY: cell_opt
    REAL(KIND=dp), INTENT(INOUT) :: st(3, 3)
    REAL(KIND=dp) :: tr

    SELECT CASE (TRIM(cell_opt%dof))
    CASE ('VOLUME')
      tr = (st(1, 1) + st(2, 2) + st(3, 3)) / 3.0_dp
      st = 0.0_dp
      st(1, 1) = tr
      st(2, 2) = tr
      st(3, 3) = tr
    CASE ('SHAPE')
      tr = (st(1, 1) + st(2, 2) + st(3, 3)) / 3.0_dp
      st(1, 1) = st(1, 1) - tr
      st(2, 2) = st(2, 2) - tr
      st(3, 3) = st(3, 3) - tr
    CASE ('AXES', 'ALL')
      CONTINUE
    CASE DEFAULT
      CONTINUE
    END SELECT
  END SUBROUTINE cell_constrain

  ! AXES: each lattice vector may only change its length.
  SUBROUTINE lattice_constrain_grad(dhda, a)
    USE cell_opt_types, ONLY: cell_opt
    REAL(KIND=dp), INTENT(INOUT) :: dhda(3, 3)
    REAL(KIND=dp), INTENT(IN) :: a(3, 3)
    REAL(KIND=dp) :: n2, proj
    INTEGER :: j

    IF (TRIM(cell_opt%dof) /= 'AXES') RETURN
    DO j = 1, 3
      n2 = DOT_PRODUCT(a(:, j), a(:, j))
      IF (n2 <= 0.0_dp) CYCLE
      proj = DOT_PRODUCT(dhda(:, j), a(:, j)) / n2
      dhda(:, j) = proj * a(:, j)
    END DO
  END SUBROUTINE lattice_constrain_grad

  ! Put the proposed cell back on the constraint set of CELL_DOF.
  SUBROUTINE cell_enforce(a)
    USE cell_opt_types, ONLY: cell_opt
    USE set_cell, ONLY: get_cell_volume
    REAL(KIND=dp), INTENT(INOUT) :: a(3, 3)
    REAL(KIND=dp) :: vol, scale, nref, nnow
    REAL(KIND=dp), POINTER :: ap(:, :)
    INTEGER :: j
    REAL(KIND=dp), TARGET :: hold(3, 3)

    SELECT CASE (TRIM(cell_opt%dof))
    CASE ('VOLUME')
      hold = a
      ap => hold
      vol = get_cell_volume(ap)
      IF (vol <= 0.0_dp .OR. vol0 <= 0.0_dp) RETURN
      scale = (vol / vol0)**(1.0_dp / 3.0_dp)
      a = scale * a0
    CASE ('SHAPE')
      hold = a
      ap => hold
      vol = get_cell_volume(ap)
      IF (vol <= 0.0_dp .OR. vol0 <= 0.0_dp) RETURN
      a = a * (vol0 / vol)**(1.0_dp / 3.0_dp)
    CASE ('AXES')
      DO j = 1, 3
        nref = SQRT(DOT_PRODUCT(a0(:, j), a0(:, j)))
        nnow = SQRT(DOT_PRODUCT(a(:, j), a(:, j)))
        IF (nref > 0.0_dp) a(:, j) = a0(:, j) * (nnow / nref)
      END DO
    END SELECT
  END SUBROUTINE cell_enforce

  ! Largest |stress - target| on the degrees of freedom that CELL_DOF leaves free.
  ! The target of component (a,b) is -P on the diagonal and 0 otherwise.
  REAL(KIND=dp) FUNCTION stress_error(st, p_au) RESULT(err)
    USE cell_opt_types, ONLY: cell_opt
    USE cell_types, ONLY: a_cell
    REAL(KIND=dp), INTENT(IN) :: st(3, 3), p_au
    REAL(KIND=dp) :: ainv(3, 3), res(3, 3), tr
    INTEGER :: i, j

    res = st
    res(1, 1) = res(1, 1) + p_au
    res(2, 2) = res(2, 2) + p_au
    res(3, 3) = res(3, 3) + p_au
    SELECT CASE (TRIM(cell_opt%dof))
    CASE ('VOLUME')
      tr = (res(1, 1) + res(2, 2) + res(3, 3)) / 3.0_dp
      err = ABS(tr)
      RETURN
    CASE ('SHAPE')
      tr = (res(1, 1) + res(2, 2) + res(3, 3)) / 3.0_dp
      res(1, 1) = res(1, 1) - tr
      res(2, 2) = res(2, 2) - tr
      res(3, 3) = res(3, 3) - tr
    CASE ('AXES')
      ! (1/Omega) dH/d ln|a_j| = a_j . (res A^-T)_j. The angles are fixed, so
      ! the remaining shear stress is not a residual.
      CALL invert3(a_cell, ainv)
      res = MATMUL(res, TRANSPOSE(ainv))
      err = 0.0_dp
      DO j = 1, 3
        err = MAX(err, ABS(DOT_PRODUCT(a_cell(:, j), res(:, j))))
      END DO
      RETURN
    END SELECT
    err = 0.0_dp
    DO j = 1, 3
      DO i = 1, 3
        err = MAX(err, ABS(res(i, j)))
      END DO
    END DO
  END FUNCTION stress_error

  REAL(KIND=dp) FUNCTION reference_volume(a) RESULT(vol)
    USE set_cell, ONLY: get_cell_volume
    REAL(KIND=dp), INTENT(IN) :: a(3, 3)
    REAL(KIND=dp), TARGET :: hold(3, 3)
    REAL(KIND=dp), POINTER :: ap(:, :)
    hold = a
    ap => hold
    vol = get_cell_volume(ap)
  END FUNCTION reference_volume

  FUNCTION identity3() RESULT(eye)
    REAL(KIND=dp) :: eye(3, 3)
    eye = 0.0_dp
    eye(1, 1) = 1.0_dp
    eye(2, 2) = 1.0_dp
    eye(3, 3) = 1.0_dp
  END FUNCTION identity3

  SUBROUTINE invert3(a, inv)
    REAL(KIND=dp), INTENT(IN) :: a(3, 3)
    REAL(KIND=dp), INTENT(OUT) :: inv(3, 3)
    REAL(KIND=dp) :: det

    det = a(1, 1) * (a(2, 2) * a(3, 3) - a(2, 3) * a(3, 2)) &
         - a(1, 2) * (a(2, 1) * a(3, 3) - a(2, 3) * a(3, 1)) &
         + a(1, 3) * (a(2, 1) * a(3, 2) - a(2, 2) * a(3, 1))
    IF (ABS(det) < 1.0e-14_dp) THEN
      WRITE(6, '(A)') 'cell_optimize: singular cell'
      STOP
    END IF
    inv(1, 1) = (a(2, 2) * a(3, 3) - a(2, 3) * a(3, 2)) / det
    inv(1, 2) = (a(1, 3) * a(3, 2) - a(1, 2) * a(3, 3)) / det
    inv(1, 3) = (a(1, 2) * a(2, 3) - a(1, 3) * a(2, 2)) / det
    inv(2, 1) = (a(2, 3) * a(3, 1) - a(2, 1) * a(3, 3)) / det
    inv(2, 2) = (a(1, 1) * a(3, 3) - a(1, 3) * a(3, 1)) / det
    inv(2, 3) = (a(1, 3) * a(2, 1) - a(1, 1) * a(2, 3)) / det
    inv(3, 1) = (a(2, 1) * a(3, 2) - a(2, 2) * a(3, 1)) / det
    inv(3, 2) = (a(1, 2) * a(3, 1) - a(1, 1) * a(3, 2)) / det
    inv(3, 3) = (a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)) / det
  END SUBROUTINE invert3

  ! Central differences of the enthalpy against the packed gradient.
  ! Each displaced geometry gets its own SCF. Enabled by AMDKIIT_CELL_GRAD_CHECK.
  SUBROUTINE cell_grad_check(p_au)
    USE cell_types, ONLY: a_cell, cell_volume, gamma_point
    USE cell_update, ONLY: cell_apply, cell_frac_from_atco
    USE do_opt, ONLY: electronic_step
    USE electronic_state, ONLY: etotal, orb
    USE ions_types, ONLY: atom_t, force, NA_MAX, sp_t
    USE mympi, ONLY: MPI_GlobSumR2
    USE parallel_env, ONLY: ionode
    USE restart_k, ONLY: k_restart_ortho
    USE stress_module, ONLY: stress_total
    USE wfn_initialize, ONLY: ortho_gs
    REAL(KIND=dp), INTENT(IN) :: p_au
    REAL(KIND=dp) :: a_save(3, 3), a_new(3, 3), frac_save(3, atom_t), frac(3, atom_t)
    REAL(KIND=dp) :: force_save(3, NA_MAX, sp_t)
    REAL(KIND=dp), ALLOCATABLE :: x(:), g(:), xp(:)
    REAL(KIND=dp) :: h, hp, hm, fd, err, worst
    INTEGER :: iv, ncheck, idx(6)

    CALL electronic_step(0)
    CALL MPI_GlobSumR2(force, 3 * NA_MAX * sp_t)
    force_save = force
    CALL stress_total()
    force = force_save
    ALLOCATE(x(nvar), g(nvar), xp(nvar))
    CALL cell_pack(x, g, p_au)
    a_save = a_cell
    CALL cell_frac_from_atco(frac_save)

    ! First atom coordinate, one diagonal lattice component of each column,
    ! and one off-diagonal lattice component.
    ncheck = 5
    idx(1) = 1
    idx(2) = 3 * atom_t + 1
    idx(3) = 3 * atom_t + 5
    idx(4) = 3 * atom_t + 9
    idx(5) = 3 * atom_t + 2
    h = 1.0e-3_dp
    worst = 0.0_dp
    DO iv = 1, ncheck
      xp = x
      xp(idx(iv)) = x(idx(iv)) + h
      CALL cell_unpack(xp, a_new, frac)
      CALL cell_apply(a_new, frac)
      IF (gamma_point) THEN
        CALL ortho_gs(orb)
      ELSE
        CALL k_restart_ortho()
      END IF
      CALL electronic_step(0)
      hp = etotal + p_au * cell_volume

      xp = x
      xp(idx(iv)) = x(idx(iv)) - h
      CALL cell_unpack(xp, a_new, frac)
      CALL cell_apply(a_new, frac)
      IF (gamma_point) THEN
        CALL ortho_gs(orb)
      ELSE
        CALL k_restart_ortho()
      END IF
      CALL electronic_step(0)
      hm = etotal + p_au * cell_volume

      fd = (hp - hm) / (2.0_dp * h)
      err = ABS(fd - g(idx(iv)))
      worst = MAX(worst, err)
      IF (ionode) WRITE(6, '(A,I4,A,ES16.8,A,ES16.8,A,ES12.4)') &
           'CELL_GRAD iv=', idx(iv), ' analytic=', g(idx(iv)), ' fd=', fd, ' err=', err
    END DO

    CALL cell_apply(a_save, frac_save)
    IF (ionode) THEN
      IF (worst < 5.0e-4_dp) THEN
        WRITE(6, '(A,ES12.4)') 'CELL_GRAD_CHECK PASS worst=', worst
      ELSE
        WRITE(6, '(A,ES12.4)') 'CELL_GRAD_CHECK FAIL worst=', worst
      END IF
    END IF
    IF (worst >= 5.0e-4_dp) STOP
  END SUBROUTINE cell_grad_check

END MODULE cell_opt_module
