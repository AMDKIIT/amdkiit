! -----------------------------------------------------------------------------
! Projection of Bloch states on atomic orbitals, for BANDS: PDOS.
!
! Equations
!   phi_mu,k(G) = N (-i)^l Ylm(k+G) R_mu(|k+G|) exp(-iG.R_atom),
!   R_mu(q) = integral of r * u_mu(r) * j_l(q*r) dr,   u = r * (radial function)
!   S(k)     = <phi_mu,k | phi_nu,k>
!   P_mu,nk  = | sum_nu [S(k)^(-1/2)]_mu,nu <phi_nu,k | psi_nk> |^2
!   The orthogonalisation is that of Loewdin. The sum of P over mu is at most
!   1. What is missing (the spilling) is the part of the state outside the
!   space of the atomic orbitals.
!
! Atomic orbitals
!   UPF:  every PP_CHI of the file.
!   CPMD: the &WAVEFUNCTION channel of each valence shell of the atom.
!   A shell without a function in the file uses the Slater orbital of the
!   starting guess. pdos_setup prints the set.
!
! Public routines
!   pdos_setup    — list of orbitals and their radial tables
!   pdos_basis    — orthogonalised orbitals at one k point
!   pdos_project  — P of the bands at one k point and spin
! -----------------------------------------------------------------------------
MODULE pdos_k
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: pdos_setup, pdos_basis, pdos_project
  PUBLIC :: pdos_nsh, pdos_nao, pdos_sh_name, pdos_sh_l, pdos_sh_is, pdos_ao_sh, pdos_ao_atom, pdos_ao_m

  INTEGER, PARAMETER :: LMAX_AO = 2          ! compute_yL has s, p and d
  REAL(dp), PARAMETER :: DQ = 0.01_dp        ! step of the radial tables (1/bohr)
  REAL(dp), PARAMETER :: S_MIN = 1.0e-6_dp   ! smallest eigenvalue of S that is kept

  INTEGER :: pdos_nsh = 0                    ! shells, summed over the species
  INTEGER :: pdos_nao = 0                    ! orbitals of the cell
  CHARACTER(LEN=12), ALLOCATABLE :: pdos_sh_name(:)   ! e.g. 3p
  INTEGER, ALLOCATABLE :: pdos_sh_l(:), pdos_sh_is(:)
  ! Of each orbital: its shell, its atom within the species, m = 1..2l+1.
  INTEGER, ALLOCATABLE :: pdos_ao_sh(:), pdos_ao_atom(:), pdos_ao_m(:)
  REAL(dp), ALLOCATABLE :: tab(:, :)         ! R_mu on the grid (i-2)*DQ
  COMPLEX(dp), ALLOCATABLE :: phi(:, :)      ! orthogonalised orbitals of the k point

CONTAINS

  SUBROUTINE pdos_stop(message)
    USE parallel_env, ONLY: ionode
    CHARACTER(LEN=*), INTENT(IN) :: message
    IF (ionode) THEN
      WRITE(6, '(A)') 'ERROR: BANDS: PDOS: ' // message
      FLUSH(6)
    END IF
    STOP 1
  END SUBROUTINE pdos_stop

  !==========================================================================
  ! pdos_setup
  !--------------------------------------------------------------------------
  ! Purpose: choose the atomic orbitals, tabulate R_mu(q), print the list.
  ! Equation: module header. Trapezoid rule on the mesh of the file: the
  !   integrand vanishes at both ends.
  ! Arguments: none.
  ! Parallelisation: none. Every rank builds the same tables.
  !==========================================================================
  SUBROUTINE pdos_setup()
    USE cell_types, ONLY: Gcutoff, twopibya
    USE ions_types, ONLY: atom_p_sp, e_config, l_upf, lmax, LSHELL, NSHELL, sp_t, symbol, &
         upf_chi_l, upf_chi_label, upf_nwfc, z, zv
    USE max_parameter_pp, ONLY: lmaxx
    USE parallel_env, ONLY: ionode
    INTEGER, PARAMETER :: MAX_SH = 100
    CHARACTER(LEN=1), PARAMETER :: LET(0:3) = (/ 's', 'p', 'd', 'f' /)
    INTEGER :: is, ish, i, n, l, m, ia, ao, nq, col, filled, nshell_n(20)
    INTEGER :: sh_col(MAX_SH), sh_l(MAX_SH), sh_is(MAX_SH), sh_slater(MAX_SH)
    CHARACTER(LEN=12) :: sh_name(MAX_SH)
    LOGICAL :: used(0:3), from_upf

    pdos_nsh = 0
    DO is = 1, sp_t
      from_upf = .FALSE.
      IF (l_upf) THEN
        IF (upf_nwfc(is) > lmaxx) CALL pdos_stop('too many PP_CHI functions in the UPF file of ' // &
             TRIM(symbol(z(is))))
        from_upf = upf_nwfc(is) > 0
        IF (from_upf) from_upf = ALL(upf_chi_l(1:upf_nwfc(is), is) >= 0)
      END IF
      IF (from_upf) THEN
        DO i = 1, upf_nwfc(is)
          CALL add_shell(is, upf_chi_l(i, is), i, 0, lower(upf_chi_label(i, is)))
        END DO
        CYCLE
      END IF
      ! Principal quantum numbers of the valence shells, in the order of setbasis.
      ish = 0
      filled = 0
      DO n = 1, 7
        DO l = 0, 3
          filled = filled + e_config(l + 1, n, z(is))
          IF (filled > z(is) - zv(is) .AND. e_config(l + 1, n, z(is)) /= 0) THEN
            ish = ish + 1
            IF (ish <= SIZE(nshell_n)) nshell_n(ish) = n
          END IF
        END DO
      END DO
      used = .FALSE.
      DO ish = 1, NSHELL(is)
        l = LSHELL(ish, is)
        col = 0
        IF (.NOT. l_upf) THEN
          IF (l + 1 <= lmax(is) .AND. .NOT. used(l)) col = l + 1
        END IF
        used(l) = .TRUE.
        CALL add_shell(is, l, col, ish, ACHAR(IACHAR('0') + nshell_n(ish)) // LET(l))
      END DO
    END DO

    ALLOCATE(pdos_sh_name(pdos_nsh), pdos_sh_l(pdos_nsh), pdos_sh_is(pdos_nsh))
    pdos_sh_name = sh_name(1:pdos_nsh)
    pdos_sh_l = sh_l(1:pdos_nsh)
    pdos_sh_is = sh_is(1:pdos_nsh)

    ! Orbital order: species, atom, shell, m.
    pdos_nao = 0
    DO i = 1, pdos_nsh
      pdos_nao = pdos_nao + atom_p_sp(sh_is(i)) * (2 * sh_l(i) + 1)
    END DO
    ALLOCATE(pdos_ao_sh(pdos_nao), pdos_ao_atom(pdos_nao), pdos_ao_m(pdos_nao))
    ao = 0
    DO is = 1, sp_t
      DO ia = 1, atom_p_sp(is)
        DO i = 1, pdos_nsh
          IF (sh_is(i) /= is) CYCLE
          DO m = 1, 2 * sh_l(i) + 1
            ao = ao + 1
            pdos_ao_sh(ao) = i
            pdos_ao_atom(ao) = ia
            pdos_ao_m(ao) = m
          END DO
        END DO
      END DO
    END DO

    ! Rows 1..nq hold q = -DQ, 0, DQ, ... for the four-point interpolation.
    nq = INT(SQRT(Gcutoff%pw) * twopibya / DQ) + 5
    ALLOCATE(tab(nq, pdos_nsh))
    DO i = 1, pdos_nsh
      IF (sh_col(i) > 0) THEN
        CALL table_from_file(sh_is(i), sh_col(i), sh_l(i), nq, tab(:, i))
      ELSE
        CALL table_from_slater(sh_is(i), sh_slater(i), sh_l(i), nq, tab(:, i))
      END IF
    END DO

    IF (ionode) THEN
      WRITE(6, '(A,I0,A)') '  PDOS: ', pdos_nao, ' atomic orbitals. Shells:'
      DO i = 1, pdos_nsh
        IF (sh_col(i) > 0) THEN
          WRITE(6, '(4X,A,1X,A,A)') symbol(z(sh_is(i))), sh_name(i), 'from the pseudopotential file'
        ELSE
          WRITE(6, '(4X,A,1X,A,A)') symbol(z(sh_is(i))), sh_name(i), &
               'Slater orbital (no function in the pseudopotential file)'
        END IF
      END DO
    END IF

  CONTAINS

    SUBROUTINE add_shell(is_, l_, col_, slater_, name_)
      INTEGER, INTENT(IN) :: is_, l_, col_, slater_
      CHARACTER(LEN=*), INTENT(IN) :: name_
      IF (l_ > LMAX_AO) CALL pdos_stop('f orbitals are not available (' // TRIM(symbol(z(is_))) // ')')
      IF (pdos_nsh == MAX_SH) CALL pdos_stop('too many atomic shells')
      pdos_nsh = pdos_nsh + 1
      sh_is(pdos_nsh) = is_
      sh_l(pdos_nsh) = l_
      sh_col(pdos_nsh) = col_
      sh_slater(pdos_nsh) = slater_
      sh_name(pdos_nsh) = name_
    END SUBROUTINE add_shell

    PURE FUNCTION lower(s) RESULT(t)
      CHARACTER(LEN=*), INTENT(IN) :: s
      CHARACTER(LEN=12) :: t
      INTEGER :: j, k
      t = ''
      k = 0
      DO j = 1, LEN_TRIM(s)
        IF (s(j:j) == ' ' .OR. k == LEN(t)) CYCLE
        k = k + 1
        t(k:k) = s(j:j)
        IF (s(j:j) >= 'A' .AND. s(j:j) <= 'Z') t(k:k) = ACHAR(IACHAR(s(j:j)) + 32)
      END DO
    END FUNCTION lower

  END SUBROUTINE pdos_setup

  ! R(q) of column col of rps. The mesh weight dr/di is PP_RAB for UPF and
  ! r*log(r(n)/r(1))/(n-1) for the logarithmic mesh of a CPMD file.
  SUBROUTINE table_from_file(is, col, l, nq, t)
    USE bessel_func, ONLY: sph_bes
    USE ions_types, ONLY: l_upf, meshw, rps, rr, rw
    INTEGER, INTENT(IN) :: is, col, l, nq
    REAL(dp), INTENT(OUT) :: t(nq)
    INTEGER :: iq, ir, n
    REAL(dp) :: q
    REAL(dp), ALLOCATABLE :: f(:)

    n = meshw(is)
    ALLOCATE(f(n))
    IF (l_upf) THEN
      f = rw(1:n, is)
    ELSE
      f = rr(1:n, is) * LOG(rr(n, is) / rr(1, is)) / REAL(n - 1, dp)
    END IF
    f = f * rr(1:n, is) * rps(1:n, is, col)
    DO iq = 2, nq
      q = (iq - 2) * DQ
      t(iq) = 0.0_dp
      DO ir = 1, n
        t(iq) = t(iq) + f(ir) * sph_bes(l, q * rr(ir, is))
      END DO
    END DO
    t(1) = (-1)**l * t(3)
    DEALLOCATE(f)
  END SUBROUTINE table_from_file

  ! R(q) of the Slater orbital of the starting guess, from its table in |G|^2.
  ! Beyond the end of that table the last value is kept: no plane wave is there.
  SUBROUTINE table_from_slater(is, ish, l, nq, t)
    USE cell_types, ONLY: Gcutoff, twopibya
    USE ions_types, ONLY: cat
    USE max_parameter_pp, ONLY: nspln
    INTEGER, INTENT(IN) :: is, ish, l, nq
    REAL(dp), INTENT(OUT) :: t(nq)
    INTEGER :: i
    REAL(dp) :: g2(nspln), x(nq - 1)
    DO i = 1, nspln
      g2(i) = (i - 1) * Gcutoff%pw / REAL(nspln - 1, dp)
    END DO
    DO i = 1, nq - 1
      x(i) = MIN(((i - 1) * DQ / twopibya)**2, g2(nspln))
    END DO
    CALL spline_inter(nspln, g2, cat(1, 1, ish, is), x, t(2), nq - 1)
    t(1) = (-1)**l * t(3)
  END SUBROUTINE table_from_slater

  !==========================================================================
  ! pdos_basis
  !--------------------------------------------------------------------------
  ! Purpose: phi <- phi S^(-1/2) at one k point, kept for pdos_project.
  ! Equation: module header. Directions of S with an eigenvalue below S_MIN
  !   (linearly dependent orbitals) are left out.
  ! Arguments:
  !   ik   intent(in)   k point
  ! Parallelisation: rows are the local plane waves. S is summed over the
  !   group, the diagonalisation is the same on each of its ranks.
  !==========================================================================
  SUBROUTINE pdos_basis(ik)
    USE cell_types, ONLY: gvec, ngpw_l, twopibya
    USE ions_types, ONLY: atom_p_sp, eigr_pw
    USE kpoint_types, ONLY: hgk, igk, ngk_l, ngkx_l, xk
    USE linalg_k, ONLY: k_overlap
    USE mympi, ONLY: MPI_GlobSumR2
    INTEGER, INTENT(IN) :: ik
    INTEGER :: nloc, m, slot, ao, i, j, l, iq, isa, info, nao
    REAL(dp) :: x
    REAL(dp), ALLOCATABLE :: kg(:, :), h2(:), y(:), rad(:), norm2(:), eig(:), rwork(:)
    COMPLEX(dp), ALLOCATABLE :: raw(:, :), s(:, :), u(:, :), sinv(:, :), work(:)

    nao = pdos_nao
    nloc = ngk_l(ik)
    ALLOCATE(raw(ngkx_l, nao), kg(3, nloc), h2(nloc), y(nloc), rad(nloc), norm2(nao))
    raw = (0.0_dp, 0.0_dp)
    DO m = 1, nloc
      slot = igk(m, ik)
      IF (slot <= ngpw_l) THEN
        kg(:, m) = xk(:, ik) + gvec(:, slot)
      ELSE
        kg(:, m) = xk(:, ik) - gvec(:, slot - ngpw_l)
      END IF
    END DO
    DO ao = 1, nao
      i = pdos_ao_sh(ao)
      l = pdos_sh_l(i)
      ! compute_yL zeroes a small |k+G|^2 argument, so pass a copy.
      h2 = hgk(1:nloc, ik)
      CALL compute_yL(l * l + pdos_ao_m(ao), nloc, h2, kg, y)
      isa = pdos_ao_atom(ao) + SUM(atom_p_sp(1:pdos_sh_is(i) - 1))
      DO m = 1, nloc
        ! Cubic interpolation. Point j of the stencil is row iq+j.
        x = SQRT(hgk(m, ik)) * twopibya / DQ
        iq = MIN(INT(x), SIZE(tab, 1) - 4)
        x = x - iq
        rad(m) = tab(iq + 1, i) * (-x * (x - 1.0_dp) * (x - 2.0_dp) / 6.0_dp) &
             + tab(iq + 2, i) * ((x + 1.0_dp) * (x - 1.0_dp) * (x - 2.0_dp) / 2.0_dp) &
             + tab(iq + 3, i) * (-(x + 1.0_dp) * x * (x - 2.0_dp) / 2.0_dp) &
             + tab(iq + 4, i) * ((x + 1.0_dp) * x * (x - 1.0_dp) / 6.0_dp)
        slot = igk(m, ik)
        IF (slot <= ngpw_l) THEN
          raw(m, ao) = y(m) * rad(m) * eigr_pw(slot, isa)
        ELSE
          raw(m, ao) = y(m) * rad(m) * CONJG(eigr_pw(slot - ngpw_l, isa))
        END IF
      END DO
      ! The factor (-i)^l drops out of |<phi|psi>|^2, also after S^(-1/2).
      norm2(ao) = SUM(ABS(raw(1:nloc, ao))**2)
    END DO
    CALL MPI_GlobSumR2(norm2, nao)
    DO ao = 1, nao
      IF (.NOT. norm2(ao) > 0.0_dp) CALL pdos_stop('an atomic orbital has zero norm')
      raw(:, ao) = raw(:, ao) / SQRT(norm2(ao))
    END DO

    ALLOCATE(s(nao, nao), u(nao, nao), eig(nao), work(4 * nao), rwork(3 * nao))
    CALL k_overlap(nloc, ngkx_l, nao, raw, nao, raw, s, nao)
    CALL ZHEEV('V', 'U', nao, s, nao, eig, work, SIZE(work), rwork, info)
    IF (info /= 0) CALL pdos_stop('the diagonalisation of the overlap matrix failed')
    DO j = 1, nao
      u(:, j) = (0.0_dp, 0.0_dp)
      IF (eig(j) > S_MIN) u(:, j) = s(:, j) / SQRT(eig(j))
    END DO
    ! sinv = S^(-1/2) = V eig^(-1/2) V^H
    ALLOCATE(sinv(nao, nao))
    CALL ZGEMM('N', 'C', nao, nao, nao, (1.0_dp, 0.0_dp), u, nao, s, nao, (0.0_dp, 0.0_dp), sinv, nao)
    IF (.NOT. ALLOCATED(phi)) ALLOCATE(phi(ngkx_l, nao))
    phi = (0.0_dp, 0.0_dp)
    IF (nloc > 0) CALL ZGEMM('N', 'N', nloc, nao, nao, (1.0_dp, 0.0_dp), raw, ngkx_l, &
         sinv, nao, (0.0_dp, 0.0_dp), phi, ngkx_l)
    DEALLOCATE(raw, kg, h2, y, rad, norm2, s, u, sinv, eig, work, rwork)
  END SUBROUTINE pdos_basis

  !==========================================================================
  ! pdos_project
  !--------------------------------------------------------------------------
  ! Purpose: P_mu,nk of the bands at the k point of the last pdos_basis call.
  ! Equation: module header.
  ! Arguments:
  !   ik                  intent(in)
  !   nbnd                intent(in)
  !   psi(ngkx_l, nbnd)   intent(in)   orthonormal bands
  !   p(pdos_nao, nbnd)   intent(out)
  ! Parallelisation: the overlap is summed over the group.
  !==========================================================================
  SUBROUTINE pdos_project(ik, nbnd, psi, p)
    USE kpoint_types, ONLY: ngk_l, ngkx_l
    USE linalg_k, ONLY: k_overlap
    INTEGER, INTENT(IN) :: ik, nbnd
    COMPLEX(dp), INTENT(IN) :: psi(ngkx_l, nbnd)
    REAL(dp), INTENT(OUT) :: p(pdos_nao, nbnd)
    COMPLEX(dp), ALLOCATABLE :: a(:, :)
    ALLOCATE(a(pdos_nao, nbnd))
    CALL k_overlap(ngk_l(ik), ngkx_l, pdos_nao, phi, nbnd, psi, a, pdos_nao)
    p = ABS(a)**2
    DEALLOCATE(a)
  END SUBROUTINE pdos_project

END MODULE pdos_k
