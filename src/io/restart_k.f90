! -----------------------------------------------------------------------------
! K4 restart files for the k path.
!
! Purpose
!   Write and read the wavefunction and the geometry state so that a file
!   written at one rank count can be read at another. Coefficients are keyed
!   by (mapgp of the +G partner, sign +1/-1), sorted by (sign, mapgp).
!   Padding rows are not written. File names are distinct from the Gamma
!   names, and the first record is a magic integer.
!
! Public routines
!   restart_write_wf_k, restart_read_wf_k
!   restart_write_geo_k, restart_read_geo_k
!   k_restart_ortho — k_orthonormalize of every k, after a geometry read
!     or an ion move
!
! AMDKIIT_K4_CHECK=1: after a successful read, and before the caller
! orthonormalises, rewrite the state just read to COEFFICIENT_K.check
! (and COORDINATE.check on the geometry path).
!
! Spec sections: 6 (restart), 5.7, section 8 K4.
! -----------------------------------------------------------------------------
MODULE restart_k
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: restart_write_wf_k, restart_read_wf_k
  PUBLIC :: restart_write_geo_k, restart_read_geo_k
  PUBLIC :: k_restart_ortho, k_restart_expect_cell

  INTEGER, PARAMETER :: K_RESTART_MAGIC = 20261122
  INTEGER, PARAMETER :: K_RESTART_UNIT = 511
  INTEGER, PARAMETER :: K_COORD_UNIT = 512
  REAL(dp), PARAMETER :: K_RESTART_TOL = 1.0e-12_dp

  ! Cell optimization: the coefficient file was written in the present cell,
  ! while the plane waves are first built for the basis cell. The header is then
  ! compared with the k of the present cell.
  LOGICAL, SAVE :: expect_on = .FALSE.
  REAL(dp), SAVE :: b_expect(3, 3) = 0.0_dp

CONTAINS

  ! b: reciprocal vectors, in units of 2*pi/a, of the cell in the file.
  SUBROUTINE k_restart_expect_cell(b)
    REAL(dp), INTENT(IN) :: b(3, 3)
    b_expect = b
    expect_on = .TRUE.
  END SUBROUTINE k_restart_expect_cell

  !==========================================================================
  ! k_restart_ortho
  !--------------------------------------------------------------------------
  ! Purpose: orthonormalise orb_k after a geometry read or an ion move.
  ! Equation (5.7): C <- C * inverse(U) from S = C^H C = U^H U, per k
  !   and per spin block. An empty block is skipped. The metric does not
  !   depend on the ionic coordinates.
  ! Arguments: none.
  ! Parallelisation: k_orthonormalize holds the MPI sum. A k pool skips
  !   k this group does not own; a zero block has no Cholesky factor.
  ! Spec section: 5.7, D6, K8.
  !==========================================================================
  SUBROUTINE k_restart_ortho()
    USE kpoint_types, ONLY: orb_k, k_nempty, ngk_l, ngkx_l, nkpt
    USE electronic_state, ONLY: open_shell, n_el_down, n_el_up, nspin_den, nstate
    USE kpoints, ONLY: k_pool_owns
    USE parallel_env, ONLY: n_cp_grps
    USE linalg_k, ONLY: k_orthonormalize
    IMPLICIT NONE
    INTEGER :: ik, n_keep

    DO ik = 1, nkpt
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) CYCLE
      END IF
      IF (open_shell .AND. nspin_den == 2) THEN
        IF (n_el_up > 0) CALL k_orthonormalize(ngk_l(ik), ngkx_l, n_el_up, orb_k(:, 1:n_el_up, ik))
        IF (n_el_down > 0) CALL k_orthonormalize(ngk_l(ik), ngkx_l, n_el_down, &
             orb_k(:, n_el_up + 1:n_el_up + n_el_down, ik))
      ELSE IF (k_nempty > 0 .AND. open_shell) THEN
        ! Geometry read runs before nspin_den is set to 2. Empty columns stay out
        ! of the occupied blocks. k_nempty = 0 keeps the single-block call.
        IF (n_el_up > 0) CALL k_orthonormalize(ngk_l(ik), ngkx_l, n_el_up, orb_k(:, 1:n_el_up, ik))
        IF (n_el_down > 0) CALL k_orthonormalize(ngk_l(ik), ngkx_l, n_el_down, &
             orb_k(:, n_el_up + 1:n_el_up + n_el_down, ik))
      ELSE
        n_keep = nstate - k_nempty
        CALL k_orthonormalize(ngk_l(ik), ngkx_l, n_keep, orb_k(:, 1:n_keep, ik))
      END IF
    END DO
  END SUBROUTINE k_restart_ortho

  SUBROUTINE restart_write_wf_k()
    IMPLICIT NONE
  CALL tm_start(TM_RESTART_WRITE)   ! timing
    CALL k_restart_write(.FALSE., .FALSE.)
  CALL tm_stop(TM_RESTART_WRITE)   ! timing
  END SUBROUTINE restart_write_wf_k

  SUBROUTINE restart_write_geo_k()
    IMPLICIT NONE
  CALL tm_start(TM_RESTART_WRITE)   ! timing
    CALL k_restart_write(.TRUE., .FALSE.)
  CALL tm_stop(TM_RESTART_WRITE)   ! timing
  END SUBROUTINE restart_write_geo_k

  SUBROUTINE restart_read_wf_k()
    IMPLICIT NONE
    CALL k_restart_read(.FALSE.)
  END SUBROUTINE restart_read_wf_k

  SUBROUTINE restart_read_geo_k()
    IMPLICIT NONE
    CALL k_restart_read(.TRUE.)
  END SUBROUTINE restart_read_geo_k

  ! Slot number, same rule as restart_write_mod. Ionode only.
  INTEGER FUNCTION k_restart_slot()
    USE run_control, ONLY: restart_nfiles, restart_write_count
    IMPLICIT NONE
    IF (restart_nfiles == 0) THEN
      k_restart_slot = restart_write_count + 1
    ELSE
      k_restart_slot = MOD(restart_write_count, restart_nfiles) + 1
    END IF
  END FUNCTION k_restart_slot

  SUBROUTINE k_restart_names(is_geo, is_check, coeff, coord)
    USE run_control, ONLY: restart_read_slot
    IMPLICIT NONE
    LOGICAL, INTENT(IN) :: is_geo, is_check
    CHARACTER(LEN=*), INTENT(OUT) :: coeff, coord
    CHARACTER(LEN=16) :: slot_str
    INTEGER :: slot

    coord = ''
    IF (is_check) THEN
      IF (is_geo) THEN
        coeff = './RESTART_GEO/COEFFICIENT_K.check'
        coord = './RESTART_GEO/COORDINATE.check'
      ELSE
        coeff = './RESTART_WF/COEFFICIENT_K.check'
      END IF
      RETURN
    END IF
    IF (is_geo) THEN
      slot = k_restart_slot()
      WRITE(slot_str, '(I0)') slot
      coeff = './RESTART_GEO/COEFFICIENT_K.' // TRIM(slot_str)
      coord = './RESTART_GEO/COORDINATE.' // TRIM(slot_str)
    ELSE
      slot = k_restart_slot()
      WRITE(slot_str, '(I0)') slot
      coeff = './RESTART_WF/COEFFICIENT_K.' // TRIM(slot_str)
    END IF
  END SUBROUTINE k_restart_names

  SUBROUTINE k_restart_read_names(is_geo, coeff, coord)
    USE run_control, ONLY: restart_read_slot
    IMPLICIT NONE
    LOGICAL, INTENT(IN) :: is_geo
    CHARACTER(LEN=*), INTENT(OUT) :: coeff, coord
    CHARACTER(LEN=16) :: slot_str

    WRITE(slot_str, '(I0)') restart_read_slot
    coord = ''
    IF (is_geo) THEN
      coeff = './RESTART_GEO/COEFFICIENT_K.' // TRIM(slot_str)
      coord = './RESTART_GEO/COORDINATE.' // TRIM(slot_str)
    ELSE
      coeff = './RESTART_WF/COEFFICIENT_K.' // TRIM(slot_str)
    END IF
  END SUBROUTINE k_restart_read_names

  ! Every rank stops when ok is 0. The message is printed on ionode.
  SUBROUTINE k_restart_stop(ok, message)
    USE parallel_env, ONLY: ionode
    USE mympi, ONLY: MPI_IBcast
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ok
    CHARACTER(LEN=*), INTENT(IN) :: message
    INTEGER :: flag(1)

    flag(1) = ok
    CALL MPI_IBcast(flag, 1)
    IF (flag(1) == 0) THEN
      IF (ionode) WRITE(6, '(A)') TRIM(message)
      STOP
    END IF
  END SUBROUTINE k_restart_stop

  LOGICAL FUNCTION k_restart_check_on()
    IMPLICIT NONE
    CHARACTER(LEN=8) :: env
    INTEGER :: length, status
    CALL GET_ENVIRONMENT_VARIABLE('AMDKIIT_K4_CHECK', env, length, status)
    k_restart_check_on = (status == 0 .AND. length >= 1 .AND. env(1:1) == '1')
  END FUNCTION k_restart_check_on

  ! Keys of the local active rows of one band. sign is +1 on a +G slot.
  SUBROUTINE k_restart_local_keys(ik, iband, nloc, maps, signs, coeffs)
    USE kpoint_types, ONLY: orb_k, igk, ngk_l
    USE cell_types, ONLY: mapgp, ngpw_l
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, iband
    INTEGER, INTENT(OUT) :: nloc
    INTEGER, INTENT(OUT) :: maps(:), signs(:)
    COMPLEX(dp), INTENT(OUT) :: coeffs(:)
    INTEGER :: m, slot

    nloc = ngk_l(ik)
    DO m = 1, nloc
      slot = igk(m, ik)
      IF (slot <= ngpw_l) THEN
        maps(m) = mapgp(slot)
        signs(m) = 1
      ELSE
        maps(m) = mapgp(slot - ngpw_l)
        signs(m) = -1
      END IF
      coeffs(m) = orb_k(m, iband, ik)
    END DO
  END SUBROUTINE k_restart_local_keys

  SUBROUTINE k_restart_sort(n, maps, signs, coeffs)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    INTEGER, INTENT(INOUT) :: maps(:), signs(:)
    COMPLEX(dp), INTENT(INOUT) :: coeffs(:)
    INTEGER :: i, j, ms, ss
    COMPLEX(dp) :: cs

    DO i = 2, n
      ms = maps(i)
      ss = signs(i)
      cs = coeffs(i)
      j = i - 1
      DO WHILE (j >= 1)
        IF (signs(j) < ss .OR. (signs(j) == ss .AND. maps(j) <= ms)) EXIT
        maps(j + 1) = maps(j)
        signs(j + 1) = signs(j)
        coeffs(j + 1) = coeffs(j)
        j = j - 1
      END DO
      maps(j + 1) = ms
      signs(j + 1) = ss
      coeffs(j + 1) = cs
    END DO
  END SUBROUTINE k_restart_sort

  INTEGER FUNCTION k_key_find(n, maps, signs, key_sign, key_map)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n, maps(:), signs(:), key_sign, key_map
    INTEGER :: lo, hi, mid

    lo = 1
    hi = n
    k_key_find = 0
    DO WHILE (lo <= hi)
      mid = (lo + hi) / 2
      IF (signs(mid) < key_sign .OR. (signs(mid) == key_sign .AND. maps(mid) < key_map)) THEN
        lo = mid + 1
      ELSE IF (signs(mid) == key_sign .AND. maps(mid) == key_map) THEN
        k_key_find = mid
        RETURN
      ELSE
        hi = mid - 1
      END IF
    END DO
  END FUNCTION k_key_find

  ! Write the coefficient records, and the coordinate record when is_geo.
  ! check_write uses the .check names and does not advance the slot counter.
  SUBROUTINE k_restart_write(is_geo, check_write)
    USE parallel_env, ONLY: cp_inter_grp, cp_ionode, ionode, n_cp_grps, ncpu
    USE run_control, ONLY: restart_write_count
    USE kpoint_types, ONLY: orb_k, ngk, ngk_l, ngkx_l, nkpt, wk, xk
    USE electronic_state, ONLY: nstate
    USE ions_types, ONLY: atco
    USE mympi, ONLY: MPI_GlobSumC2, MPI_IBcast, MPI_RecvC, MPI_RecvI, MPI_SendC, MPI_SendI
    IMPLICIT NONE
    LOGICAL, INTENT(IN) :: is_geo, check_write
    CHARACTER(LEN=200) :: coeff_file, coord_file
    CHARACTER(LEN=240) :: message
    INTEGER :: ik, iband, nloc, n_remote, n_tot, ip, ios, ok, i
    INTEGER :: flag(1), nmsg(1)
    INTEGER, ALLOCATABLE :: maps(:), signs(:), lmaps(:), lsigns(:)
    COMPLEX(dp), ALLOCATABLE :: coeffs(:), lcoeffs(:), c0_saved(:, :, :)

    ! Group 0 writes the file. Non-owned slices are zero until this sum.
    ! The partial orb_k is restored so a later density is not multiplied.
    IF (n_cp_grps > 1) THEN
      ALLOCATE(c0_saved(ngkx_l, nstate, nkpt))
      c0_saved = orb_k
      CALL MPI_GlobSumC2(orb_k, ngkx_l * nstate * nkpt, cp_inter_grp)
    END IF

    IF (ionode) CALL k_restart_names(is_geo, check_write, coeff_file, coord_file)
    ok = 1
    message = ''
    IF (ionode) THEN
      OPEN(UNIT=K_RESTART_UNIT, FILE=TRIM(coeff_file), STATUS='REPLACE', FORM='UNFORMATTED', IOSTAT=ios)
      IF (ios /= 0) THEN
        ok = 0
        message = 'ERROR: k-point restart file could not be opened: ' // TRIM(coeff_file)
      ELSE
        WRITE(K_RESTART_UNIT) K_RESTART_MAGIC
        WRITE(K_RESTART_UNIT) nkpt, nstate
        WRITE(K_RESTART_UNIT) xk(1:3, 1:nkpt)
        WRITE(K_RESTART_UNIT) wk(1:nkpt)
        WRITE(K_RESTART_UNIT) ngk(1:nkpt)
      END IF
    END IF
    CALL k_restart_stop(ok, message)

    DO ik = 1, nkpt
      ALLOCATE(lmaps(MAX(ngk_l(ik), 1)), lsigns(MAX(ngk_l(ik), 1)), lcoeffs(MAX(ngk_l(ik), 1)))
      IF (cp_ionode) ALLOCATE(maps(MAX(ngk(ik), 1)), signs(MAX(ngk(ik), 1)), coeffs(MAX(ngk(ik), 1)))
      DO iband = 1, nstate
        CALL k_restart_local_keys(ik, iband, nloc, lmaps, lsigns, lcoeffs)
        n_tot = 0
        IF (cp_ionode) THEN
          IF (nloc > 0) THEN
            maps(1:nloc) = lmaps(1:nloc)
            signs(1:nloc) = lsigns(1:nloc)
            coeffs(1:nloc) = lcoeffs(1:nloc)
          END IF
          n_tot = nloc
          DO ip = 2, ncpu
            CALL MPI_RecvI(nmsg, 1, ip, 7101)
            n_remote = nmsg(1)
            IF (n_remote > 0) THEN
              CALL MPI_RecvI(maps(n_tot + 1), n_remote, ip, 7102)
              CALL MPI_RecvI(signs(n_tot + 1), n_remote, ip, 7103)
              CALL MPI_RecvC(coeffs(n_tot + 1), n_remote, ip, 7104)
            END IF
            n_tot = n_tot + n_remote
          END DO
        ELSE
          nmsg(1) = nloc
          CALL MPI_SendI(nmsg, 1, 1, 7101)
          IF (nloc > 0) THEN
            CALL MPI_SendI(lmaps, nloc, 1, 7102)
            CALL MPI_SendI(lsigns, nloc, 1, 7103)
            CALL MPI_SendC(lcoeffs, nloc, 1, 7104)
          END IF
        END IF

        ok = 1
        message = ''
        IF (cp_ionode) THEN
          IF (n_tot /= ngk(ik)) THEN
            ok = 0
            message = 'ERROR: k-point restart gather does not match ngk'
          ELSE IF (n_tot > 0) THEN
            CALL k_restart_sort(n_tot, maps, signs, coeffs)
            DO i = 2, n_tot
              IF (signs(i) == signs(i - 1) .AND. maps(i) == maps(i - 1)) THEN
                ok = 0
                message = 'ERROR: k-point restart gather has a repeated G key'
              END IF
            END DO
          END IF
        END IF
        flag(1) = ok
        IF (cp_ionode) flag(1) = ok
        CALL MPI_IBcast(flag, 1)
        IF (flag(1) == 0) THEN
          IF (ionode) WRITE(6, '(A)') TRIM(message)
          STOP
        END IF
        IF (ionode .AND. n_tot > 0) THEN
          WRITE(K_RESTART_UNIT) maps(1:n_tot)
          WRITE(K_RESTART_UNIT) signs(1:n_tot)
          WRITE(K_RESTART_UNIT) coeffs(1:n_tot)
        END IF
      END DO
      DEALLOCATE(lmaps, lsigns, lcoeffs)
      IF (cp_ionode) DEALLOCATE(maps, signs, coeffs)
    END DO

    IF (ionode) CLOSE(K_RESTART_UNIT)
    IF (is_geo .AND. ionode) THEN
      OPEN(UNIT=K_COORD_UNIT, FILE=TRIM(coord_file), STATUS='REPLACE', FORM='UNFORMATTED')
      WRITE(K_COORD_UNIT) atco
      CLOSE(K_COORD_UNIT)
    END IF
    IF (ionode .AND. .NOT. check_write) restart_write_count = restart_write_count + 1
    IF (n_cp_grps > 1) THEN
      orb_k = c0_saved
      DEALLOCATE(c0_saved)
    END IF
  END SUBROUTINE k_restart_write

  SUBROUTINE k_restart_read(is_geo)
    USE parallel_env, ONLY: cp_ionode, ionode, ncpu
    USE kpoint_types, ONLY: orb_k, igk, ngk, ngk_l, nkpt, wk, xk, xkf
    USE cell_types, ONLY: mapgp, ngpw_l
    USE electronic_state, ONLY: nstate
    USE ions_types, ONLY: atco, na_max, sp_t
    USE mympi, ONLY: MPI_GlobSumI2s, MPI_RBcast, MPI_RecvC, MPI_RecvI, MPI_SendC, MPI_SendI
    IMPLICIT NONE
    LOGICAL, INTENT(IN) :: is_geo
    CHARACTER(LEN=200) :: coeff_file, coord_file
    CHARACTER(LEN=240) :: message
    CHARACTER(LEN=32) :: reason
    LOGICAL :: fex_coeff, fex_coord
    INTEGER :: ok, ios, magic, nkt, nst, ik, iband, ip, m, slot, idx
    INTEGER :: key_map, key_sign, hits, missing, ng
    INTEGER, ALLOCATABLE :: maps(:), signs(:), ng_file(:)
    REAL(dp), ALLOCATABLE :: xk_file(:, :), wk_file(:)
    REAL(dp) :: xk_want(3, nkpt)
    COMPLEX(dp), ALLOCATABLE :: coeffs(:)

    xk_want = xk(1:3, 1:nkpt)
    IF (expect_on) xk_want = MATMUL(b_expect, xkf(1:3, 1:nkpt))
    CALL k_restart_read_names(is_geo, coeff_file, coord_file)
    ok = 1
    message = ''
    fex_coeff = .FALSE.
    fex_coord = .FALSE.
    IF (cp_ionode) THEN
      INQUIRE(FILE=TRIM(coeff_file), EXIST=fex_coeff)
      IF (is_geo) INQUIRE(FILE=TRIM(coord_file), EXIST=fex_coord)
      IF (.NOT. is_geo .AND. .NOT. fex_coeff) THEN
        ok = 0
        message = 'ERROR: k-point wavefunction restart file not found: ' // TRIM(coeff_file)
      ELSE IF (is_geo .AND. .NOT. (fex_coeff .AND. fex_coord)) THEN
        ok = 0
        message = 'ERROR: k-point geometry restart file(s) not found: ' // TRIM(coeff_file)
      END IF
    END IF
    CALL k_restart_stop(ok, message)

    IF (is_geo) THEN
      IF (cp_ionode) THEN
        OPEN(UNIT=K_COORD_UNIT, FILE=TRIM(coord_file), STATUS='OLD', FORM='UNFORMATTED')
        READ(K_COORD_UNIT) atco
        CLOSE(K_COORD_UNIT)
      END IF
      CALL MPI_RBcast(atco, 3 * na_max * sp_t)
    END IF

    ok = 1
    message = ''
    reason = ''
    IF (cp_ionode) THEN
      OPEN(UNIT=K_RESTART_UNIT, FILE=TRIM(coeff_file), STATUS='OLD', FORM='UNFORMATTED', IOSTAT=ios)
      IF (ios /= 0) THEN
        ok = 0
        reason = 'open'
      ELSE
        READ(K_RESTART_UNIT, IOSTAT=ios) magic
        IF (ios /= 0 .OR. magic /= K_RESTART_MAGIC) THEN
          ok = 0
          reason = 'magic'
        END IF
      END IF
      IF (ok == 1) THEN
        READ(K_RESTART_UNIT, IOSTAT=ios) nkt, nst
        IF (ios /= 0 .OR. nkt /= nkpt .OR. nst /= nstate) THEN
          ok = 0
          IF (nkt /= nkpt) THEN
            reason = 'nkpt'
          ELSE
            reason = 'nstate'
          END IF
        END IF
      END IF
      IF (ok == 1) THEN
        ALLOCATE(xk_file(3, nkpt), wk_file(nkpt), ng_file(nkpt))
        READ(K_RESTART_UNIT, IOSTAT=ios) xk_file
        IF (ios /= 0 .OR. MAXVAL(ABS(xk_file - xk_want)) > K_RESTART_TOL) THEN
          ok = 0
          reason = 'xk'
        END IF
        IF (ok == 1) THEN
          READ(K_RESTART_UNIT, IOSTAT=ios) wk_file
          IF (ios /= 0 .OR. MAXVAL(ABS(wk_file - wk(1:nkpt))) > K_RESTART_TOL) THEN
            ok = 0
            reason = 'wk'
          END IF
        END IF
        IF (ok == 1) THEN
          READ(K_RESTART_UNIT, IOSTAT=ios) ng_file
          IF (ios /= 0 .OR. ANY(ng_file /= ngk(1:nkpt))) THEN
            ok = 0
            reason = 'ngk'
          END IF
        END IF
        DEALLOCATE(xk_file, wk_file, ng_file)
      END IF
      IF (ok == 0) message = 'ERROR: k-point restart header mismatch: ' // TRIM(reason)
    END IF
    CALL k_restart_stop(ok, message)

    DO ik = 1, nkpt
      ng = ngk(ik)
      ALLOCATE(maps(MAX(ng, 1)), signs(MAX(ng, 1)), coeffs(MAX(ng, 1)))
      DO iband = 1, nstate
        IF (ng > 0) THEN
          IF (cp_ionode) THEN
            READ(K_RESTART_UNIT) maps(1:ng)
            READ(K_RESTART_UNIT) signs(1:ng)
            READ(K_RESTART_UNIT) coeffs(1:ng)
            DO ip = 2, ncpu
              CALL MPI_SendI(maps, ng, ip, 7202)
              CALL MPI_SendI(signs, ng, ip, 7203)
              CALL MPI_SendC(coeffs, ng, ip, 7204)
            END DO
          ELSE
            CALL MPI_RecvI(maps, ng, 1, 7202)
            CALL MPI_RecvI(signs, ng, 1, 7203)
            CALL MPI_RecvC(coeffs, ng, 1, 7204)
          END IF
        END IF
        orb_k(:, iband, ik) = (0.0_dp, 0.0_dp)
        hits = 0
        missing = 0
        DO m = 1, ngk_l(ik)
          slot = igk(m, ik)
          IF (slot <= ngpw_l) THEN
            key_map = mapgp(slot)
            key_sign = 1
          ELSE
            key_map = mapgp(slot - ngpw_l)
            key_sign = -1
          END IF
          idx = k_key_find(ng, maps, signs, key_sign, key_map)
          IF (idx == 0) THEN
            missing = 1
          ELSE
            orb_k(m, iband, ik) = coeffs(idx)
            hits = hits + 1
          END IF
        END DO
        CALL MPI_GlobSumI2s(hits)
        CALL MPI_GlobSumI2s(missing)
        IF (missing /= 0 .OR. hits /= ng) THEN
          IF (ionode) WRITE(6, '(A)') 'ERROR: k-point restart header mismatch: coefficients do not match the local G list'
          STOP
        END IF
      END DO
      DEALLOCATE(maps, signs, coeffs)
    END DO

    IF (cp_ionode) CLOSE(K_RESTART_UNIT)
    IF (k_restart_check_on()) CALL k_restart_write(is_geo, .TRUE.)
  END SUBROUTINE k_restart_read

END MODULE restart_k
