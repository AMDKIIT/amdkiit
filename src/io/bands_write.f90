! -----------------------------------------------------------------------------
! Output of TASK: BANDS.
!
! Public routines
!   bands_write_files — EIGENVALUES.dat for every k set, bands.dat for a PATH
!   bands_write_gap   — band edges and gaps on standard output
! Both are called on the world I/O rank only.
! -----------------------------------------------------------------------------
MODULE bands_write
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: bands_write_files, bands_write_gap

  REAL(dp), PARAMETER :: HA_EV = 27.211386245988_dp
  INTEGER, PARAMETER :: OUT_UNIT = 522

CONTAINS

  !==========================================================================
  ! bands_write_files
  !--------------------------------------------------------------------------
  ! Purpose: write the eigenvalues.
  !   EIGENVALUES.dat: one line per eigenvalue: spin, ik, n, k (crystal, as
  !     given in the input), weight, eps in Ha and in eV.
  !   bands.dat, PATH only: one line per k: x, then the NBND energies in eV.
  !     A blank line marks a break of the path, two blank lines the next spin
  !     (gnuplot index 1).
  ! Equation: x is that of kpath_axis, in units of 2*pi/a.
  ! Arguments:
  !   nbnd, nspin              intent(in)
  !   eps(nbnd, nkpt, nspin)   intent(in)  Ha
  !   nk                       intent(in)  k points to write, 1..nk (nkpt, or
  !                                        fewer after MAXRUNTIME)
  ! Parallelisation: none.
  !==========================================================================
  SUBROUTINE bands_write_files(nbnd, nspin, eps, nk)
    USE cell_types, ONLY: b_cell
    USE kpath, ONLY: kpath_axis, kpath_break, kpath_label, kpath_present, kpath_vertex
    USE kpoint_types, ONLY: nkpt, wk, xkf_in
    INTEGER, INTENT(IN) :: nbnd, nspin, nk
    REAL(dp), INTENT(IN) :: eps(nbnd, nkpt, nspin)
    INTEGER :: ik, is, n
    REAL(dp), ALLOCATABLE :: x(:)

    OPEN(UNIT=OUT_UNIT, FILE='EIGENVALUES.dat', STATUS='REPLACE')
    WRITE(OUT_UNIT, '(A)') '# spin    ik     n        k1            k2            k3        weight' // &
         '          eps (Ha)          eps (eV)'
    DO is = 1, nspin
      DO ik = 1, nk
        DO n = 1, nbnd
          WRITE(OUT_UNIT, '(I5,2I7,3F14.8,F13.8,2F18.10)') is, ik, n, xkf_in(:, ik), wk(ik), &
               eps(n, ik, is), eps(n, ik, is) * HA_EV
        END DO
      END DO
    END DO
    CLOSE(OUT_UNIT)
    WRITE(6, '(A)') '  Eigenvalues written to EIGENVALUES.dat'
    IF (.NOT. kpath_present) RETURN

    ALLOCATE(x(nkpt))
    CALL kpath_axis(b_cell, x)
    OPEN(UNIT=OUT_UNIT, FILE='bands.dat', STATUS='REPLACE')
    WRITE(OUT_UNIT, '(A)') '# x (2pi/a), then the band energies (eV)'
    DO ik = 1, nk
      IF (kpath_vertex(ik) > 0) WRITE(OUT_UNIT, '(A,F12.6,3F10.5,2X,A)') '# vertex x, k: ', &
           x(ik), xkf_in(:, ik), TRIM(kpath_label(kpath_vertex(ik)))
    END DO
    DO is = 1, nspin
      IF (is > 1) WRITE(OUT_UNIT, '(/)')
      IF (nspin > 1) WRITE(OUT_UNIT, '(A,I0)') '# spin ', is
      DO ik = 1, nk
        IF (kpath_break(ik)) WRITE(OUT_UNIT, '(A)') ''
        WRITE(OUT_UNIT, '(F12.6,*(F14.6))') x(ik), eps(:, ik, is) * HA_EV
      END DO
    END DO
    CLOSE(OUT_UNIT)
    DEALLOCATE(x)
    WRITE(6, '(A)') '  Band structure written to bands.dat'
  END SUBROUTINE bands_write_files

  !==========================================================================
  ! bands_write_gap
  !--------------------------------------------------------------------------
  ! Purpose: band edges over the k points of the run.
  ! Equation: VBM = max_ks eps(N_s,k,s), CBM = min_ks eps(N_s+1,k,s),
  !   gap = CBM - VBM. The direct gap is min_ks [eps(N_s+1,k,s) - eps(N_s,k,s)].
  !   N_s is the number of occupied bands of spin s. The edges are those of
  !   the k points given, not of the whole zone.
  ! Arguments:
  !   nbnd, nspin, nocc(2)     intent(in)
  !   eps(nbnd, nkpt, nspin)   intent(in)  Ha
  ! Parallelisation: none.
  !==========================================================================
  SUBROUTINE bands_write_gap(nbnd, nspin, nocc, eps)
    USE kpoint_types, ONLY: nkpt, xkf_in
    INTEGER, INTENT(IN) :: nbnd, nspin, nocc(2)
    REAL(dp), INTENT(IN) :: eps(nbnd, nkpt, nspin)
    INTEGER :: ik, is, kv, kc, kd, sv, sc, sd
    REAL(dp) :: vbm, cbm, direct

    IF (ANY(nocc(1:nspin) + 1 > nbnd)) THEN
      WRITE(6, '(A)') '  No gap printed: NBND has no empty band'
      RETURN
    END IF
    vbm = -HUGE(1.0_dp)
    cbm = HUGE(1.0_dp)
    direct = HUGE(1.0_dp)
    kv = 0; kc = 0; kd = 0; sv = 0; sc = 0; sd = 0
    DO is = 1, nspin
      DO ik = 1, nkpt
        IF (eps(nocc(is) + 1, ik, is) < cbm) THEN
          cbm = eps(nocc(is) + 1, ik, is)
          kc = ik
          sc = is
        END IF
        IF (nocc(is) < 1) CYCLE
        IF (eps(nocc(is), ik, is) > vbm) THEN
          vbm = eps(nocc(is), ik, is)
          kv = ik
          sv = is
        END IF
        IF (eps(nocc(is) + 1, ik, is) - eps(nocc(is), ik, is) < direct) THEN
          direct = eps(nocc(is) + 1, ik, is) - eps(nocc(is), ik, is)
          kd = ik
          sd = is
        END IF
      END DO
    END DO
    CALL edge_line('Highest occupied (eV) = ', vbm, kv, sv)
    CALL edge_line('Lowest empty     (eV) = ', cbm, kc, sc)
    IF (cbm > vbm) THEN
      WRITE(6, '(A,F12.6)') '  Band gap         (eV) = ', (cbm - vbm) * HA_EV
    ELSE
      WRITE(6, '(A,F12.6,A)') '  Band overlap     (eV) = ', (vbm - cbm) * HA_EV, &
           '  (no gap: the integer occupations of the SCF do not describe a metal)'
    END IF
    CALL edge_line('Smallest direct  (eV) = ', direct, kd, sd)

  CONTAINS

    SUBROUTINE edge_line(text, e, k, s)
      CHARACTER(LEN=*), INTENT(IN) :: text
      REAL(dp), INTENT(IN) :: e
      INTEGER, INTENT(IN) :: k, s
      WRITE(6, '(2X,A,F12.6,A,3F10.5)', ADVANCE='NO') text, e * HA_EV, '   at k = ', xkf_in(:, k)
      IF (nspin > 1) WRITE(6, '(A,I0)', ADVANCE='NO') '  spin ', s
      WRITE(6, '(A)') ''
    END SUBROUTINE edge_line

  END SUBROUTINE bands_write_gap

END MODULE bands_write
