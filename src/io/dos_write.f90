! -----------------------------------------------------------------------------
! Density of states from the eigenvalues of TASK: BANDS on a k mesh.
!
! Equations
!   D_s(E)    = g sum_nk w_k gauss(E - eps_nks),  gauss of width DOS_SIGMA
!   N_s(E)    = integral of D_s up to E
!   D_mu,s(E) = g sum_nk w_k P_mu,nks gauss(E - eps_nks),  P of pdos_k
!   The weights w_k are scaled to a sum of 1. g = 2 for closed shell and 1 per
!   spin for open shell. Units: states/eV per cell, E in eV.
!
! Public routines
!   dos_write_files   — DOS.dat, and with PDOS also PDOS.dat, PDOS_atoms.dat
!   dos_write_charges — Loewdin populations on standard output
! Both are called on the world I/O rank only.
! -----------------------------------------------------------------------------
MODULE dos_write
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: dos_write_files, dos_write_charges

  REAL(dp), PARAMETER :: HA_EV = 27.211386245988_dp
  INTEGER, PARAMETER :: OUT_UNIT = 523

CONTAINS

  !==========================================================================
  ! dos_write_files
  !--------------------------------------------------------------------------
  ! Purpose: write the density of states.
  !   DOS.dat:        E, D(E), N(E)
  !   PDOS.dat:       E, one column per species and shell (sum over its atoms
  !                   and over m), then the sum of the columns
  !   PDOS_atoms.dat: E, one column per atomic orbital
  !   The second spin follows after two blank lines (gnuplot index 1).
  ! Equation: module header. The energy step is DOS_SIGMA/10. States above the
  !   highest band computed are missing, so the grid ends at the lowest energy
  !   of that band, or just above the highest occupied level if that is higher.
  ! Arguments:
  !   nbnd, nspin, nocc(2)          intent(in)
  !   eps(nbnd, nkpt, nspin)        intent(in)  Ha
  !   nao                           intent(in)  0 without PDOS
  !   proj(nao, nbnd, nkpt, nspin)  intent(in)
  ! Parallelisation: none.
  !==========================================================================
  SUBROUTINE dos_write_files(nbnd, nspin, nocc, eps, nao, proj)
    USE ions_types, ONLY: symbol, z
    USE kpoint_types, ONLY: nkpt, wk
    USE pdos_k, ONLY: pdos_ao_atom, pdos_ao_m, pdos_ao_sh, pdos_nsh, pdos_sh_is, pdos_sh_l, pdos_sh_name
    USE run_control, ONLY: bands
    INTEGER, INTENT(IN) :: nbnd, nspin, nocc(2), nao
    REAL(dp), INTENT(IN) :: eps(nbnd, nkpt, nspin), proj(nao, nbnd, nkpt, nspin)
    CHARACTER(LEN=4), PARAMETER :: MNAME(9) = &
         (/ '    ', 'x   ', 'z   ', 'y   ', 'xy  ', 'xz  ', 'z2  ', 'yz  ', 'x2y2' /)
    REAL(dp), PARAMETER :: WIDTH = 6.0_dp    ! the Gaussian is cut at WIDTH*sigma
    REAL(dp) :: sigma, step, e0, e, x, w, g, vbm, complete, top
    INTEGER :: ne, ie, i1, i2, is, ik, n, ao, sh, l
    REAL(dp), ALLOCATABLE :: d(:, :), cum(:, :), full(:, :), pa(:, :, :), ps(:, :, :)
    CHARACTER(LEN=24), ALLOCATABLE :: sh_col(:), ao_col(:)

    sigma = bands%dos_sigma
    step = 0.1_dp * sigma
    vbm = -HUGE(1.0_dp)
    DO is = 1, nspin
      IF (nocc(is) > 0) vbm = MAX(vbm, MAXVAL(eps(nocc(is), :, is)) * HA_EV)
    END DO
    complete = MINVAL(eps(nbnd, :, :)) * HA_EV
    top = MAX(complete, vbm + WIDTH * sigma)
    e0 = FLOOR((MINVAL(eps) * HA_EV - WIDTH * sigma) / step) * step
    ne = CEILING((top - e0) / step) + 1

    ALLOCATE(d(ne, nspin), cum(ne, nspin), full(ne + 1, nspin), pa(nao, ne, nspin), ps(pdos_nsh, ne, nspin))
    d = 0.0_dp
    cum = 0.0_dp
    full = 0.0_dp
    pa = 0.0_dp
    ps = 0.0_dp
    g = REAL(3 - nspin, dp) / SUM(wk(1:nkpt))
    DO is = 1, nspin
      DO ik = 1, nkpt
        w = g * wk(ik)
        DO n = 1, nbnd
          e = eps(n, ik, is) * HA_EV
          i1 = MAX(1, CEILING((e - WIDTH * sigma - e0) / step) + 1)
          i2 = MIN(ne, FLOOR((e + WIDTH * sigma - e0) / step) + 1)
          DO ie = i1, i2
            x = (e0 + (ie - 1) * step - e) / sigma
            cum(ie, is) = cum(ie, is) + w * 0.5_dp * ERFC(-x / SQRT(2.0_dp))
            x = w * EXP(-0.5_dp * x * x) / (sigma * SQRT(2.0_dp * ACOS(-1.0_dp)))
            d(ie, is) = d(ie, is) + x
            IF (nao > 0) pa(:, ie, is) = pa(:, ie, is) + x * proj(:, n, ik, is)
          END DO
          ! Every point above the window has the whole state.
          IF (i2 < ne) full(MAX(i2, 0) + 1, is) = full(MAX(i2, 0) + 1, is) + w
        END DO
      END DO
      x = 0.0_dp
      DO ie = 1, ne
        x = x + full(ie, is)
        cum(ie, is) = cum(ie, is) + x
      END DO
    END DO

    CALL open_file('DOS.dat', 'Density of states (states/eV per cell)')
    WRITE(OUT_UNIT, '(A)') '# E(eV) DOS electrons_below_E'
    DO is = 1, nspin
      CALL spin_header(is)
      DO ie = 1, ne
        WRITE(OUT_UNIT, '(F12.5,2F16.8)') e0 + (ie - 1) * step, d(ie, is), cum(ie, is)
      END DO
    END DO
    CLOSE(OUT_UNIT)
    WRITE(6, '(A,F8.4,A)') '  Density of states written to DOS.dat, DOS_SIGMA (eV) = ', sigma
    WRITE(6, '(A,F12.6)') '  DOS complete below (eV) = ', complete - WIDTH * sigma
    IF (nao == 0) RETURN

    ALLOCATE(sh_col(pdos_nsh), ao_col(nao))
    DO sh = 1, pdos_nsh
      sh_col(sh) = TRIM(ADJUSTL(symbol(z(pdos_sh_is(sh))))) // '_' // TRIM(pdos_sh_name(sh))
    END DO
    DO ao = 1, nao
      sh = pdos_ao_sh(ao)
      l = pdos_sh_l(sh)
      WRITE(ao_col(ao), '(A,I0,4A)') TRIM(ADJUSTL(symbol(z(pdos_sh_is(sh))))), pdos_ao_atom(ao), '_', &
           TRIM(pdos_sh_name(sh)), TRIM(MNAME(l * l + pdos_ao_m(ao)))
      ps(sh, :, :) = ps(sh, :, :) + pa(ao, :, :)
    END DO

    CALL open_file('PDOS.dat', 'Projected density of states (states/eV per cell), species and shell')
    WRITE(OUT_UNIT, '(*(A,1X))') '# E(eV)', (TRIM(sh_col(sh)), sh = 1, pdos_nsh), 'sum'
    DO is = 1, nspin
      CALL spin_header(is)
      DO ie = 1, ne
        WRITE(OUT_UNIT, '(F12.5,*(F14.7))') e0 + (ie - 1) * step, ps(:, ie, is), SUM(ps(:, ie, is))
      END DO
    END DO
    CLOSE(OUT_UNIT)

    CALL open_file('PDOS_atoms.dat', 'Projected density of states (states/eV per cell), every atomic orbital')
    WRITE(OUT_UNIT, '(*(A,1X))') '# E(eV)', (TRIM(ao_col(ao)), ao = 1, nao)
    DO is = 1, nspin
      CALL spin_header(is)
      DO ie = 1, ne
        WRITE(OUT_UNIT, '(F12.5,*(F14.7))') e0 + (ie - 1) * step, pa(:, ie, is)
      END DO
    END DO
    CLOSE(OUT_UNIT)
    WRITE(6, '(A)') '  Projected density of states written to PDOS.dat and PDOS_atoms.dat'

  CONTAINS

    SUBROUTINE open_file(name, title)
      CHARACTER(LEN=*), INTENT(IN) :: name, title
      OPEN(UNIT=OUT_UNIT, FILE=name, STATUS='REPLACE')
      WRITE(OUT_UNIT, '(2A)') '# ', title
      WRITE(OUT_UNIT, '(A,F12.6)') '# Gaussian broadening (eV) = ', sigma
      WRITE(OUT_UNIT, '(A,F12.6)') '# Highest occupied (eV) = ', vbm
      WRITE(OUT_UNIT, '(A,F12.6)') '# Complete below (eV) = ', complete - WIDTH * sigma
    END SUBROUTINE open_file

    SUBROUTINE spin_header(s)
      INTEGER, INTENT(IN) :: s
      IF (s > 1) WRITE(OUT_UNIT, '(/)')
      IF (nspin > 1) WRITE(OUT_UNIT, '(A,I0)') '# spin ', s
    END SUBROUTINE spin_header

  END SUBROUTINE dos_write_files

  !==========================================================================
  ! dos_write_charges
  !--------------------------------------------------------------------------
  ! Purpose: print the electrons on each atom and shell.
  ! Equation: Q_a,shell = sum_s g sum_k w_k sum_(n occupied) sum_m P_mu,nks.
  !   The spilling is 1 - sum(Q)/N, the part of the occupied states outside
  !   the space of the atomic orbitals.
  ! Arguments: those of dos_write_files.
  ! Parallelisation: none.
  !==========================================================================
  SUBROUTINE dos_write_charges(nbnd, nspin, nocc, nao, proj)
    USE ions_types, ONLY: symbol, z
    USE kpoint_types, ONLY: nkpt, wk
    USE pdos_k, ONLY: pdos_ao_atom, pdos_ao_sh, pdos_nsh, pdos_sh_is, pdos_sh_name
    INTEGER, INTENT(IN) :: nbnd, nspin, nocc(2), nao
    REAL(dp), INTENT(IN) :: proj(nao, nbnd, nkpt, nspin)
    INTEGER :: is, ik, ao, a0, a1, sh
    REAL(dp) :: q(nao, 2), g, qs(pdos_nsh), nel
    CHARACTER(LEN=8) :: name

    q = 0.0_dp
    g = REAL(3 - nspin, dp) / SUM(wk(1:nkpt))
    DO is = 1, nspin
      DO ik = 1, nkpt
        q(:, is) = q(:, is) + g * wk(ik) * SUM(proj(:, 1:nocc(is), ik, is), DIM=2)
      END DO
    END DO
    WRITE(6, '(A)') '  Loewdin populations (electrons)'
    a0 = 1
    DO WHILE (a0 <= nao)
      ! Orbitals a0..a1 belong to one atom.
      a1 = a0
      DO WHILE (a1 < nao)
        IF (pdos_ao_atom(a1 + 1) /= pdos_ao_atom(a0) .OR. &
             pdos_sh_is(pdos_ao_sh(a1 + 1)) /= pdos_sh_is(pdos_ao_sh(a0))) EXIT
        a1 = a1 + 1
      END DO
      qs = 0.0_dp
      DO ao = a0, a1
        qs(pdos_ao_sh(ao)) = qs(pdos_ao_sh(ao)) + SUM(q(ao, :))
      END DO
      WRITE(name, '(A,I0)') TRIM(ADJUSTL(symbol(z(pdos_sh_is(pdos_ao_sh(a0)))))), pdos_ao_atom(a0)
      WRITE(6, '(4X,A,A,F9.4)', ADVANCE='NO') name, 'total ', SUM(q(a0:a1, :))
      DO sh = pdos_ao_sh(a0), pdos_ao_sh(a1)
        WRITE(6, '(2X,A,F9.4)', ADVANCE='NO') TRIM(pdos_sh_name(sh)), qs(sh)
      END DO
      IF (nspin > 1) WRITE(6, '(A,F9.4)', ADVANCE='NO') '  spin 1 - spin 2 ', SUM(q(a0:a1, 1) - q(a0:a1, 2))
      WRITE(6, '(A)') ''
      a0 = a1 + 1
    END DO
    nel = REAL(3 - nspin, dp) * SUM(nocc(1:nspin))
    WRITE(6, '(A,F9.4,A,F9.4,A,F8.5)') '    sum ', SUM(q), ' of ', nel, ' electrons, spilling = ', &
         1.0_dp - SUM(q) / nel
  END SUBROUTINE dos_write_charges

END MODULE dos_write
