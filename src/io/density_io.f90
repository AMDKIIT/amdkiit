! -----------------------------------------------------------------------------
! Density file: the converged valence density rho(G) of an SCF run, read back
! by TASK: BANDS.
!
! Purpose
!   Write and read rho(G) on the half sphere |G|^2 < Gcutoff%rho. Coefficients
!   are keyed by the Miller indices of G. mapgp is not used as a key: its order
!   inside a shell of equal |G| depends on the cutoff of the wavefunction
!   G list, and that list grows with the largest |k| of the run.
!   A file written at one rank count and one k set can be read at another.
!
! Public routines
!   density_write — recompute rho from the final orbitals and write it
!   density_read  — check the header, read rho(G) into rho_g
!
! File (unformatted, sequential), written by the world I/O rank:
!   magic, version
!   nspin, ng, n_el, n_el_up, n_el_down, sp_t, atom_t
!   nrgrids(3)
!   a_cell(3,3) (bohr), cutoff%pw, cutoff%rho (Ry)
!   func_string(3), scale(3)
!   atom_p_sp(sp_t), z(sp_t), pseudopotential file names without the path
!   positions(3, atom_t) (bohr)
!   mill(3, ng)
!   rho(ng), one record per spin column. Column 1 is the total density and
!   column 2, when present, the density of spin 2 (the layout of rho_g).
! -----------------------------------------------------------------------------
MODULE density_io
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: density_write, density_read

  INTEGER, PARAMETER :: DENSITY_MAGIC = 20261221
  INTEGER, PARAMETER :: DENSITY_VERSION = 1
  INTEGER, PARAMETER :: DENSITY_UNIT = 521
  REAL(dp), PARAMETER :: HEADER_TOL = 1.0e-6_dp
  ! Electrons. An SCF density integrates to N_el far below this.
  REAL(dp), PARAMETER :: CHARGE_TOL = 1.0e-5_dp

CONTAINS

  ! Every rank of the group stops when ok is 0 on the I/O rank of the group.
  SUBROUTINE density_stop(ok, message)
    USE parallel_env, ONLY: ionode
    USE mympi, ONLY: MPI_IBcast
    INTEGER, INTENT(IN) :: ok
    CHARACTER(LEN=*), INTENT(IN) :: message
    INTEGER :: flag(1)
    flag(1) = ok
    CALL MPI_IBcast(flag, 1)
    IF (flag(1) == 0) THEN
      IF (ionode) THEN
        WRITE(6, '(A)') 'ERROR: density file: ' // TRIM(message)
        FLUSH(6)
      END IF
      STOP 1
    END IF
  END SUBROUTINE density_stop

  ! Miller indices of the local density G vectors, the rule of
  ! compute_gvec_gvec2: G = h*b1 + k*b2 + l*b3.
  SUBROUTINE density_millers(mill)
    USE cell_types, ONLY: inyh, ngrho_l, nrgrids
    INTEGER, INTENT(OUT) :: mill(3, ngrho_l)
    INTEGER :: ig
    DO ig = 1, ngrho_l
      mill(1:3, ig) = inyh(1:3, ig) - (nrgrids(1:3) / 2 + 1)
    END DO
  END SUBROUTINE density_millers

  ! File name of the pseudopotential of species is, without the directory.
  CHARACTER(LEN=80) FUNCTION density_ppname(is)
    USE ions_types, ONLY: ppfile
    INTEGER, INTENT(IN) :: is
    density_ppname = ppfile(is)(INDEX(ppfile(is), '/', BACK=.TRUE.) + 1:)
  END FUNCTION density_ppname

  ! Electrons in rho_g(:,1): cell_volume * rho(G=0).
  REAL(dp) FUNCTION density_charge()
    USE cell_types, ONLY: cell_volume, g0_stat
    USE electronic_state, ONLY: rho_g
    USE mympi, ONLY: MPI_GlobSumR2s
    density_charge = 0.0_dp
    IF (g0_stat) density_charge = cell_volume * REAL(rho_g(1, 1), dp)
    CALL MPI_GlobSumR2s(density_charge)
  END FUNCTION density_charge

  !==========================================================================
  ! density_write
  !--------------------------------------------------------------------------
  ! Purpose: write the density of the final orbitals.
  ! Equation: rho(r) = sum_k w_k sum_n f_n |u_nk(r)|^2 / Omega, then
  !   rho(G) = FT[rho(r)]. It is recomputed here because the last step of a
  !   minimizer moves the orbitals after rho_g was set.
  !   A density that did not reach the SCF tolerance is written with a warning.
  ! Arguments:
  !   filename  intent(in)
  ! Parallelisation: each group gathers on its own I/O rank. Only the world
  !   I/O rank writes.
  !==========================================================================
  SUBROUTINE density_write(filename)
    USE cell_types, ONLY: a_cell, cutoff, gamma_point, ngrho_l, nrgrids
    USE electronic_state, ONLY: func_string, gmax, n_el_down, n_el_up, nspin_den, &
         nstate, occ, open_shell, rho_g, scale, tn_velec
    USE ions_types, ONLY: atco, atom_p_sp, atom_t, sp_t, z
    USE parallel_env, ONLY: cp_ionode, ionode, ncpu
    USE run_control, ONLY: dav, scf_converged, wf_opt
    USE density, ONLY: eval_density, rhor2g
    USE density_k, ONLY: eval_density_k
    USE mympi, ONLY: MPI_GlobSumI2s, MPI_RecvC, MPI_RecvI, MPI_SendC, MPI_SendI
    CHARACTER(LEN=*), INTENT(IN) :: filename
    INTEGER :: ng, ip, off, n_remote, ispin, ios, ok, is, ia, isa, nup, ndown
    INTEGER :: nmsg(1)
    INTEGER, ALLOCATABLE :: lmill(:, :), mill(:, :), counts(:)
    REAL(dp) :: charge
    REAL(dp), ALLOCATABLE :: pos(:, :)
    CHARACTER(LEN=80), ALLOCATABLE :: ppname(:)
    LOGICAL :: converged
    COMPLEX(dp), ALLOCATABLE :: lrho(:), rho_all(:, :)

    IF (gamma_point) THEN
      CALL eval_density
    ELSE
      CALL eval_density_k
    END IF
    CALL rhor2g

    charge = density_charge()
    ok = 1
    IF (ABS(charge - SUM(occ(1:nstate))) > CHARGE_TOL) ok = 0
    IF (ok == 0 .AND. ionode) WRITE(6, '(A,F16.8,A,I0)') &
         'density_write: integrated density = ', charge, ', electrons = ', NINT(SUM(occ(1:nstate)))
    CALL density_stop(ok, 'the density does not integrate to the number of electrons')

    ng = ngrho_l
    CALL MPI_GlobSumI2s(ng)
    ALLOCATE(lmill(3, MAX(ngrho_l, 1)), lrho(MAX(ngrho_l, 1)))
    CALL density_millers(lmill)
    IF (cp_ionode) THEN
      ALLOCATE(mill(3, ng), rho_all(ng, nspin_den), counts(ncpu))
      mill(:, 1:ngrho_l) = lmill(:, 1:ngrho_l)
      counts(1) = ngrho_l
      off = ngrho_l
      DO ip = 2, ncpu
        CALL MPI_RecvI(nmsg, 1, ip, 7301)
        n_remote = nmsg(1)
        counts(ip) = n_remote
        IF (n_remote > 0) CALL MPI_RecvI(mill(1, off + 1), 3 * n_remote, ip, 7302)
        off = off + n_remote
      END DO
    ELSE
      nmsg(1) = ngrho_l
      CALL MPI_SendI(nmsg, 1, 1, 7301)
      IF (ngrho_l > 0) CALL MPI_SendI(lmill, 3 * ngrho_l, 1, 7302)
    END IF
    DO ispin = 1, nspin_den
      lrho(1:ngrho_l) = rho_g(1:ngrho_l, ispin)
      IF (cp_ionode) THEN
        rho_all(1:ngrho_l, ispin) = lrho(1:ngrho_l)
        off = ngrho_l
        DO ip = 2, ncpu
          IF (counts(ip) > 0) CALL MPI_RecvC(rho_all(off + 1, ispin), counts(ip), ip, 7303)
          off = off + counts(ip)
        END DO
      ELSE IF (ngrho_l > 0) THEN
        CALL MPI_SendC(lrho, ngrho_l, 1, 7303)
      END IF
    END DO

    ok = 1
    IF (ionode) THEN
      nup = 0
      ndown = 0
      IF (open_shell) THEN
        nup = n_el_up
        ndown = n_el_down
      END IF
      ALLOCATE(pos(3, atom_t), ppname(sp_t))
      isa = 0
      DO is = 1, sp_t
        ppname(is) = density_ppname(is)
        DO ia = 1, atom_p_sp(is)
          isa = isa + 1
          pos(1:3, isa) = atco(1:3, ia, is)
        END DO
      END DO
      OPEN(UNIT=DENSITY_UNIT, FILE=TRIM(filename), STATUS='REPLACE', FORM='UNFORMATTED', IOSTAT=ios)
      IF (ios /= 0) THEN
        ok = 0
      ELSE
        WRITE(DENSITY_UNIT) DENSITY_MAGIC, DENSITY_VERSION
        WRITE(DENSITY_UNIT) nspin_den, ng, tn_velec, nup, ndown, sp_t, atom_t
        WRITE(DENSITY_UNIT) nrgrids(1:3)
        WRITE(DENSITY_UNIT) a_cell(1:3, 1:3), cutoff%pw, cutoff%rho
        WRITE(DENSITY_UNIT) func_string(1:3), scale(1:3)
        WRITE(DENSITY_UNIT) atom_p_sp(1:sp_t), z(1:sp_t), ppname
        WRITE(DENSITY_UNIT) pos
        WRITE(DENSITY_UNIT) mill
        DO ispin = 1, nspin_den
          WRITE(DENSITY_UNIT) rho_all(1:ng, ispin)
        END DO
        CLOSE(DENSITY_UNIT)
        WRITE(6, '(A,A,A,I0,A,F14.8)') 'Density written to ', TRIM(filename), &
             ' : G vectors = ', ng, ', electrons = ', charge
        converged = gmax < wf_opt%g_cutoff
        IF (dav%solver == 'davidson') converged = scf_converged
        IF (.NOT. converged) WRITE(6, '(A)') &
             'WARNING: the SCF is not converged. Do not use this density for bands.'
      END IF
      DEALLOCATE(pos, ppname)
    END IF
    CALL density_stop(ok, 'could not be opened for writing: ' // TRIM(filename))
    DEALLOCATE(lmill, lrho)
    IF (cp_ionode) DEALLOCATE(mill, rho_all, counts)
  END SUBROUTINE density_write

  !==========================================================================
  ! density_read
  !--------------------------------------------------------------------------
  ! Purpose: fill rho_g from a density file.
  ! Equation: rho_g(ig, s) = rho_file(h, k, l; s) for the Miller indices of ig.
  !   The G list must be the same set: same cell, cutoff and FFT mesh.
  !   Afterwards cell_volume * rho(G=0) must equal the number of electrons.
  ! Arguments:
  !   filename  intent(in)
  ! Parallelisation: the I/O rank of every group reads the file and
  !   broadcasts it inside the group. A failed check stops every rank.
  !==========================================================================
  SUBROUTINE density_read(filename)
    USE cell_types, ONLY: a_cell, cutoff, ngrho_l, nrgrids
    USE electronic_state, ONLY: func_string, n_el_down, n_el_up, nspin_den, &
         nstate, occ, open_shell, rho_g, scale, tn_velec
    USE ions_types, ONLY: atco, atom_p_sp, atom_t, sp_t, z
    USE parallel_env, ONLY: cp_ionode, ionode
    USE mympi, ONLY: MPI_GlobSumI2s, MPI_IBcast, MPI_RBcast
    CHARACTER(LEN=*), INTENT(IN) :: filename
    CHARACTER(LEN=200) :: message
    CHARACTER(LEN=20) :: func_file(3)
    CHARACTER(LEN=80), ALLOCATABLE :: ppname(:)
    INTEGER :: ok, ios, magic, version, head(7), mesh(3), ng, ispin, ig, is, ia, isa
    INTEGER :: lo(3), hi(3), hits, nbuf(1), h, k, l, nup, ndown
    REAL(dp) :: cell(3, 3), cut(2), scale_file(3), charge
    LOGICAL :: exists
    INTEGER, ALLOCATABLE :: nat(:), zat(:), mill(:, :), lmill(:, :), table(:, :, :)
    REAL(dp), ALLOCATABLE :: pos(:, :), buf(:, :)
    COMPLEX(dp), ALLOCATABLE :: rho_all(:)

    ok = 1
    message = ''
    ng = 0
    IF (cp_ionode) THEN
      INQUIRE(FILE=TRIM(filename), EXIST=exists)
      IF (.NOT. exists) THEN
        ok = 0
        message = 'not found: ' // TRIM(filename)
      ELSE
        OPEN(UNIT=DENSITY_UNIT, FILE=TRIM(filename), STATUS='OLD', ACTION='READ', &
             FORM='UNFORMATTED', IOSTAT=ios)
        magic = 0
        version = 0
        IF (ios == 0) READ(DENSITY_UNIT, IOSTAT=ios) magic, version
        IF (ios /= 0 .OR. magic /= DENSITY_MAGIC .OR. version /= DENSITY_VERSION) THEN
          ok = 0
          message = 'not an AMDKIIT density file: ' // TRIM(filename)
        END IF
      END IF
      IF (ok == 1) THEN
        nup = 0
        ndown = 0
        IF (open_shell) THEN
          nup = n_el_up
          ndown = n_el_down
        END IF
        head = 0
        mesh = 0
        READ(DENSITY_UNIT, IOSTAT=ios) head
        IF (ios == 0) READ(DENSITY_UNIT, IOSTAT=ios) mesh
        IF (ios == 0) READ(DENSITY_UNIT, IOSTAT=ios) cell, cut
        IF (ios == 0) READ(DENSITY_UNIT, IOSTAT=ios) func_file, scale_file
        ng = head(2)
        IF (ios /= 0) THEN
          ok = 0
          message = 'the header could not be read'
        ELSE IF (head(1) /= nspin_den) THEN
          ok = 0
          message = 'OPEN_SHELL differs from the SCF run'
        ELSE IF (head(3) /= tn_velec .OR. head(4) /= nup .OR. head(5) /= ndown) THEN
          ok = 0
          message = 'the electron count (CHARGE, MULTIPLICITY) differs from the SCF run'
        ELSE IF (MAXVAL(ABS(cell - a_cell(1:3, 1:3))) > HEADER_TOL) THEN
          ok = 0
          message = 'the cell differs from the SCF run'
        ELSE IF (ABS(cut(1) - cutoff%pw) > HEADER_TOL .OR. ABS(cut(2) - cutoff%rho) > HEADER_TOL) THEN
          ok = 0
          message = 'WAVEFUNCTION_CUTOFF differs from the SCF run'
        ELSE IF (ANY(mesh /= nrgrids(1:3))) THEN
          ok = 0
          message = 'the FFT mesh differs from the SCF run'
        ELSE IF (ANY(func_file /= func_string) .OR. MAXVAL(ABS(scale_file - scale)) > HEADER_TOL) THEN
          ok = 0
          message = 'the DFT functional differs from the SCF run'
        ELSE IF (head(6) /= sp_t .OR. head(7) /= atom_t) THEN
          ok = 0
          message = 'the atoms differ from the SCF run'
        END IF
      END IF
      IF (ok == 1) THEN
        ALLOCATE(nat(sp_t), zat(sp_t), ppname(sp_t), pos(3, atom_t))
        READ(DENSITY_UNIT, IOSTAT=ios) nat, zat, ppname
        IF (ios == 0) READ(DENSITY_UNIT, IOSTAT=ios) pos
        IF (ios /= 0) THEN
          ok = 0
          message = 'the atoms could not be read'
        ELSE IF (ANY(nat /= atom_p_sp(1:sp_t)) .OR. ANY(zat /= z(1:sp_t))) THEN
          ok = 0
          message = 'the atoms differ from the SCF run'
        ELSE
          isa = 0
          DO is = 1, sp_t
            IF (ppname(is) /= density_ppname(is)) THEN
              ok = 0
              message = 'the pseudopotential files differ from the SCF run'
            END IF
            DO ia = 1, atom_p_sp(is)
              isa = isa + 1
              IF (MAXVAL(ABS(pos(1:3, isa) - atco(1:3, ia, is))) > HEADER_TOL) THEN
                ok = 0
                message = 'the atomic positions differ from the SCF run'
              END IF
            END DO
          END DO
        END IF
      END IF
      IF (ok == 1) THEN
        ALLOCATE(mill(3, ng))
        READ(DENSITY_UNIT, IOSTAT=ios) mill
        IF (ios /= 0) THEN
          ok = 0
          message = 'the G vectors could not be read'
        END IF
      END IF
    END IF
    CALL density_stop(ok, message)

    nbuf(1) = ng
    CALL MPI_IBcast(nbuf, 1)
    ng = nbuf(1)
    IF (.NOT. ALLOCATED(mill)) ALLOCATE(mill(3, ng))
    CALL MPI_IBcast(mill, 3 * ng)
    lo = MINVAL(mill, DIM=2)
    hi = MAXVAL(mill, DIM=2)
    ALLOCATE(table(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)))
    table = 0
    DO ig = 1, ng
      table(mill(1, ig), mill(2, ig), mill(3, ig)) = ig
    END DO

    ! Same set of G vectors: every local G is in the file and none is left.
    ALLOCATE(lmill(3, MAX(ngrho_l, 1)))
    CALL density_millers(lmill)
    hits = 0
    DO ig = 1, ngrho_l
      IF (ALL(lmill(:, ig) >= lo) .AND. ALL(lmill(:, ig) <= hi)) THEN
        IF (table(lmill(1, ig), lmill(2, ig), lmill(3, ig)) > 0) hits = hits + 1
      END IF
    END DO
    nbuf(1) = ngrho_l
    CALL MPI_GlobSumI2s(hits)
    CALL MPI_GlobSumI2s(nbuf(1))
    ok = 1
    IF (hits /= ng .OR. nbuf(1) /= ng) ok = 0
    CALL density_stop(ok, 'the G vectors differ from this run')

    ALLOCATE(rho_all(ng), buf(2, ng))
    DO ispin = 1, nspin_den
      ok = 1
      IF (cp_ionode) THEN
        READ(DENSITY_UNIT, IOSTAT=ios) rho_all
        IF (ios /= 0) ok = 0
      END IF
      CALL density_stop(ok, 'the density could not be read')
      IF (cp_ionode) THEN
        buf(1, :) = REAL(rho_all, dp)
        buf(2, :) = AIMAG(rho_all)
      END IF
      CALL MPI_RBcast(buf, 2 * ng)
      DO ig = 1, ngrho_l
        h = lmill(1, ig)
        k = lmill(2, ig)
        l = lmill(3, ig)
        rho_g(ig, ispin) = CMPLX(buf(1, table(h, k, l)), buf(2, table(h, k, l)), KIND=dp)
      END DO
    END DO
    IF (cp_ionode) CLOSE(DENSITY_UNIT)
    DEALLOCATE(mill, lmill, table, rho_all, buf)
    IF (ALLOCATED(pos)) DEALLOCATE(nat, zat, ppname, pos)

    charge = density_charge()
    ok = 1
    IF (ABS(charge - SUM(occ(1:nstate))) > CHARGE_TOL) ok = 0
    CALL density_stop(ok, 'the density does not integrate to the number of electrons')
    IF (ionode) WRITE(6, '(A,A,A,I0,A,F14.8)') 'Density read from ', TRIM(filename), &
         ' : G vectors = ', ng, ', electrons = ', charge
  END SUBROUTINE density_read

END MODULE density_io
