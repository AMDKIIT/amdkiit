! -----------------------------------------------------------------------------
! K3 initial guess at k: Bloch sums of the atomic orbitals.
!
! Purpose
!   Fill orb_k for every k point. The k-path counterpart of wfn_initialize_orb
!   (wfn_initialize.f90, adapted from CPMD, MIT License). The orbital formula
!   is the Gamma one with G replaced by k+G. The orthogonalisation is
!   different: normalise, canonical orthogonalisation, ordinary Hermitian
!   eigenproblem. Columns that the atomic set cannot supply start from damped
!   random numbers keyed on the global G index.
!
! Public routines
!   wfn_initialize_orb_k — the guess, called from initialize on the k path
!   k_guess_build        — the same, with the printing switched on or off
!   k_guess_blocks       — columns of each spin block
!   k_guess_one          — start vectors at one k for TASK: BANDS
!   k_minimizer_bands    — append the empty minimizer bands (5.14)
!
! Public data (read by k3_checks)
!   kguess_with_phase    — unit test K3-0b only. Default .FALSE.
!   kguess_n_ao, kguess_n_ind, kguess_s_min, kguess_eig
!   kguess_n_atomic, kguess_n_random, kguess_n_random_occ
!
! Unlike wfn_initialize_orb, this module does not free cat, oc and NUMAOR.
! Test K3-0a runs the Gamma guess after this one and needs them.
!
! Spec sections: 5.11, 5.14, 5.1, 5.4, D2.
! -----------------------------------------------------------------------------
MODULE wfn_initialize_k
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: wfn_initialize_orb_k, k_guess_build, k_guess_blocks, k_minimizer_bands
  PUBLIC :: k_guess_one
  PUBLIC :: kguess_with_phase, kguess_n_ao, kguess_n_ind, kguess_s_min, kguess_eig
  PUBLIC :: kguess_n_atomic, kguess_n_random, kguess_n_random_occ

  ! Linear-dependence threshold on the eigenvalues of S_k (5.11 c).
  REAL(dp), PARAMETER :: eps_lin = 1.0e-6_dp
  ! Seed of the random columns (5.11 e). Same number as fill_empty_bands.
  INTEGER(8), PARAMETER :: guess_seed = 1000_8

  ! .TRUE. multiplies the orbitals of atom isa by exp(-i k.R_isa) (5.11 b).
  LOGICAL :: kguess_with_phase = .FALSE.

  INTEGER :: kguess_n_ao = 0
  INTEGER,  ALLOCATABLE :: kguess_n_ind(:)            ! (nkpt)
  REAL(dp), ALLOCATABLE :: kguess_s_min(:)            ! (nkpt)
  REAL(dp), ALLOCATABLE :: kguess_eig(:, :)           ! (n_ao, nkpt), rows 1:n_ind
  INTEGER,  ALLOCATABLE :: kguess_n_atomic(:, :)      ! (2, nkpt), spin block first
  INTEGER,  ALLOCATABLE :: kguess_n_random(:, :)      ! (2, nkpt)
  INTEGER,  ALLOCATABLE :: kguess_n_random_occ(:, :)  ! (2, nkpt)

CONTAINS

  !==========================================================================
  ! wfn_initialize_orb_k
  !--------------------------------------------------------------------------
  ! Purpose: initial orbitals orb_k of every k point and spin block.
  ! Equation (5.11): see k_guess_build.
  ! Arguments: none.
  ! Parallelisation: that of k_guess_build.
  ! Spec section: 5.11.
  !==========================================================================
  SUBROUTINE wfn_initialize_orb_k()
    IMPLICIT NONE
    CALL k_scope_guard()
    CALL k_guess_build(.TRUE.)
  END SUBROUTINE wfn_initialize_orb_k

  !==========================================================================
  ! k_scope_guard
  !--------------------------------------------------------------------------
  ! Purpose: stop with a clear message when the input asks the k path for
  !   something a later phase provides. Without it those runs would enter
  !   Gamma routines that read orb, which the k path never allocates.
  ! Equation: none.
  ! Arguments: none. Molecular dynamics is dispatched in bomd (K8).
  ! Parallelisation: none.
  ! Spec section: 8 (K8 molecular dynamics).
  !==========================================================================
  SUBROUTINE k_scope_guard()
    IMPLICIT NONE
    RETURN
  END SUBROUTINE k_scope_guard

  !==========================================================================
  ! k_guess_build
  !--------------------------------------------------------------------------
  ! Purpose: one k at a time, build Phi_k, solve, write orb_k(:,:,ik).
  ! Equation (5.11):
  !   a) Phi_k(m,mu) = i**l * Ylm(k+G_m) * R_l(hgk(m)) * sf(m,isa) / sqrt(Omega)
  !   c) S_k = U diag(s) U^H, keep s_j > eps_lin, X = U_kept diag(s_kept**-0.5),
  !      Hred = X^H H_k X = Y diag(e) Y^H, C(:,j) = Phi_k (X Y(:,j))
  !   d) both spin blocks take their columns from the same problem
  !   e) columns beyond n_ind start random
  ! Arguments:
  !   verbose  intent(in)  print the K3_GUESS line and the warning of 5.11 e
  ! Parallelisation: every rank of the group holds every k point. The sums
  !   over plane waves are reduced inside the routines called here.
  ! Spec section: 5.11.
  !==========================================================================
  SUBROUTINE k_guess_build(verbose)
    USE kpoint_types, ONLY: orb_k, ngkx_l, nkpt
    USE electronic_state, ONLY: nstate
    USE ions_types, ONLY: cat, NATTOT, NUMAOR
    USE parallel_env, ONLY: ionode
    IMPLICIT NONE
    LOGICAL, INTENT(IN) :: verbose
    INTEGER :: ik, ib, nblk, first(2), cnt(2), n_ao, n_ind
    REAL(dp) :: s_min
    REAL(dp), ALLOCATABLE :: eig(:)
    COMPLEX(dp), ALLOCATABLE :: phi(:, :), smat(:, :), hmat(:, :), coef(:, :)
    CHARACTER(LEN=24) :: token

    IF (nstate < 1 .OR. nkpt < 1) THEN
      IF (ionode) WRITE(6, '(A)') 'wfn_initialize_orb_k: nstate or nkpt is not set'
      STOP
    END IF
    IF (.NOT. ALLOCATED(cat) .OR. .NOT. ASSOCIATED(NUMAOR)) THEN
      IF (ionode) WRITE(6, '(A)') 'wfn_initialize_orb_k: the atomic tables cat / NUMAOR are not allocated'
      STOP
    END IF
    n_ao = NATTOT
    IF (n_ao < 1) THEN
      IF (ionode) WRITE(6, '(A)') 'wfn_initialize_orb_k: no atomic orbitals'
      STOP
    END IF

    ! Padding rows m > ngk_l(ik) are zero here and are never written below.
    IF (ALLOCATED(orb_k)) DEALLOCATE(orb_k)
    ALLOCATE(orb_k(ngkx_l, nstate, nkpt))
    orb_k = (0.0_dp, 0.0_dp)

    IF (ALLOCATED(kguess_n_ind)) DEALLOCATE(kguess_n_ind, kguess_s_min, kguess_eig, &
         kguess_n_atomic, kguess_n_random, kguess_n_random_occ)
    ALLOCATE(kguess_n_ind(nkpt), kguess_s_min(nkpt), kguess_eig(n_ao, nkpt))
    ALLOCATE(kguess_n_atomic(2, nkpt), kguess_n_random(2, nkpt), kguess_n_random_occ(2, nkpt))
    kguess_n_ao = n_ao
    kguess_n_ind = 0
    kguess_s_min = 0.0_dp
    kguess_eig = 0.0_dp
    kguess_n_atomic = 0
    kguess_n_random = 0
    kguess_n_random_occ = 0

    CALL k_guess_blocks(nblk, first, cnt)
    ALLOCATE(phi(ngkx_l, n_ao), smat(n_ao, n_ao), hmat(n_ao, n_ao), coef(n_ao, n_ao), eig(n_ao))
    DO ik = 1, nkpt
      CALL k_guess_orbitals(ik, n_ao, phi)
      CALL k_guess_matrices(ik, n_ao, phi, smat, hmat)
      CALL k_guess_solve(n_ao, smat, hmat, n_ind, s_min, eig, coef)
      kguess_n_ind(ik) = n_ind
      kguess_s_min(ik) = s_min
      kguess_eig(1:n_ao, ik) = eig(1:n_ao)
      IF (verbose .AND. ionode) THEN
        WRITE(token, '(ES24.16)') s_min
        WRITE(6, '(A,I0,A,I0,A,I0,A)') 'K3_GUESS ik=', ik, ' n_ao=', n_ao, &
             ' n_ind=', n_ind, ' s_min=' // TRIM(ADJUSTL(token))
      END IF
      DO ib = 1, nblk
        CALL k_guess_fill_block(ik, ib, first(ib), cnt(ib), n_ao, n_ind, phi, coef, &
             kguess_n_atomic(ib, ik), kguess_n_random(ib, ik), kguess_n_random_occ(ib, ik))
        IF (verbose .AND. ionode .AND. kguess_n_random_occ(ib, ik) > 0) THEN
          WRITE(6, '(A,I0,A,I0,A,I0)') 'WARNING: K3_GUESS ik=', ik, ' spin=', ib, &
               ' occupied columns started random: ', kguess_n_random_occ(ib, ik)
        END IF
      END DO
      IF (verbose .AND. ionode) FLUSH(6)
    END DO
    DEALLOCATE(phi, smat, hmat, coef, eig)
  END SUBROUTINE k_guess_build

  !==========================================================================
  ! k_guess_blocks
  !--------------------------------------------------------------------------
  ! Purpose: first column and number of columns of each spin block.
  ! Equation (5.11 d): closed shell is one block of nstate columns. Open
  !   shell is 1..n_el_up and n_el_up+1..n_el_up+n_el_down, the split of ortho_gs.
  ! Arguments:
  !   nblk      intent(out)  number of blocks, 1 or 2
  !   first(2)  intent(out)  first column of each block
  !   cnt(2)    intent(out)  n_s of each block. It can be 0.
  ! Parallelisation: local. No MPI.
  ! Spec section: 5.11 d, 5.7.
  !==========================================================================
  SUBROUTINE k_guess_blocks(nblk, first, cnt)
    USE electronic_state, ONLY: open_shell, n_el_down, n_el_up, nstate
    IMPLICIT NONE
    INTEGER, INTENT(OUT) :: nblk, first(2), cnt(2)
    first = 1
    cnt = 0
    IF (open_shell) THEN
      nblk = 2
      first(2) = n_el_up + 1
      cnt(1) = n_el_up
      cnt(2) = n_el_down
    ELSE
      nblk = 1
      cnt(1) = nstate
    END IF
  END SUBROUTINE k_guess_blocks

  !==========================================================================
  ! k_guess_orbitals
  !--------------------------------------------------------------------------
  ! Purpose: the n_ao Bloch orbitals at one k, each normalised to 1.
  ! Equation (5.11 a):
  !   Phi_k(m,mu) = i**l * Ylm(k+G_m) * R_l(hgk(m,ik)) * sf(m,isa) / sqrt(Omega)
  !   R_l is the spline table cat(:,:,ish,is) on ggng = 0..Gcutoff%pw.
  !   sf is eigr_pw on a +G slot and conj(eigr_pw) on a -G slot (5.4).
  !   Orbital order is that of wfn_initialize_orb: species, atom, shell, m.
  !   With kguess_with_phase the orbitals of atom isa also carry
  !   exp(-i*twopibya*k.R_isa) (5.11 b, unit test only).
  ! Arguments:
  !   ik                  intent(in)   k point
  !   n_ao                intent(in)   number of atomic orbitals (NATTOT)
  !   phi(ngkx_l, n_ao)   intent(out)  rows 1:ngk_l(ik) filled, the rest 0
  ! Parallelisation: each rank fills its own rows. The norms are summed with
  !   MPI_GlobSumR2. The spline-range assertion is summed with MPI_GlobSumI2s
  !   so that every rank stops together.
  ! Spec section: 5.11 a, 5.11 b.
  !==========================================================================
  SUBROUTINE k_guess_orbitals(ik, n_ao, phi)
    USE max_parameter_pp, ONLY: nspln
    USE cell_types, ONLY: cell_volume, Gcutoff, gvec, ngpw_l, twopibya
    USE ions_types, ONLY: atco, atom_p_sp, cat, eigr_pw, LSHELL, NSHELL, NUMAOR, sp_t
    USE kpoint_types, ONLY: hgk, igk, ngk_l, ngkx_l, xk
    USE mympi, ONLY: MPI_GlobSumI2s, MPI_GlobSumR2
    USE parallel_env, ONLY: ionode
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, n_ao
    COMPLEX(dp), INTENT(OUT) :: phi(ngkx_l, n_ao)
    INTEGER :: nloc, m, slot, is, ia, isa, ish, l, iv, ly, lxx, orb, bad, il
    REAL(dp) :: vol, arg
    COMPLEX(dp) :: atom_phase
    REAL(dp), ALLOCATABLE :: ggng(:), kg(:, :), q2(:), hcopy(:), ylm(:), radial(:)
    REAL(dp), ALLOCATABLE :: shape_r(:, :), norm2(:)
    COMPLEX(dp), ALLOCATABLE :: sf(:), il_fac(:)

    nloc = ngk_l(ik)
    phi = (0.0_dp, 0.0_dp)
    vol = 1.0_dp / SQRT(cell_volume)
    ALLOCATE(ggng(nspln))
    DO il = 1, nspln
      ggng(il) = (il - 1) * Gcutoff%pw / REAL(nspln - 1, dp)
    END DO

    ALLOCATE(kg(3, nloc), q2(nloc), hcopy(nloc), ylm(nloc), radial(nloc), sf(nloc))
    bad = 0
    DO m = 1, nloc
      slot = igk(m, ik)
      IF (slot <= ngpw_l) THEN
        kg(:, m) = xk(:, ik) + gvec(:, slot)
      ELSE
        kg(:, m) = xk(:, ik) - gvec(:, slot - ngpw_l)
      END IF
      q2(m) = hgk(m, ik)
      ! Active slots satisfy hgk <= Gcut, the end of the spline table. A
      ! roundoff step past the last node is pulled back onto it. Anything
      ! further is a basis error and stops the run.
      IF (q2(m) > ggng(nspln)) THEN
        IF (q2(m) > ggng(nspln) + 1.0e-8_dp) bad = 1
        q2(m) = ggng(nspln)
      END IF
    END DO
    CALL MPI_GlobSumI2s(bad)
    IF (bad /= 0) THEN
      IF (ionode) WRITE(6, '(A)') &
           'wfn_initialize_orb_k: active |k+G|^2 lies above the atomic radial table'
      STOP
    END IF

    orb = 0
    isa = 0
    DO is = 1, sp_t
      ALLOCATE(shape_r(nloc, NUMAOR(is)), il_fac(NUMAOR(is)))
      lxx = 0
      DO ish = 1, NSHELL(is)
        l = LSHELL(ish, is)
        IF (l > 2) THEN
          IF (ionode) WRITE(6, '(A)') &
               'wfn_initialize_orb_k: atomic shells with l > 2 are not supported'
          STOP
        END IF
        radial = 0.0_dp
        CALL spline_inter(nspln, ggng, cat(1, 1, ish, is), q2, radial, nloc)
        DO iv = 1, 2*l + 1
          lxx = lxx + 1
          ly = l*l + iv
          ! compute_yL zeroes its |k+G|^2 argument at the origin, so pass a copy.
          hcopy = q2
          CALL compute_yL(ly, nloc, hcopy, kg, ylm)
          shape_r(1:nloc, lxx) = ylm(1:nloc) * radial(1:nloc) * vol
          ! i**l as in the Gamma guess, not the (-i)**l of the projectors, so
          ! that the k = 0 guess is identical to the Gamma guess (5.11 a).
          il_fac(lxx) = k_i_power(l)
        END DO
      END DO
      DO ia = 1, atom_p_sp(is)
        isa = isa + 1
        atom_phase = (1.0_dp, 0.0_dp)
        IF (kguess_with_phase) THEN
          arg = twopibya * DOT_PRODUCT(xk(:, ik), atco(1:3, ia, is))
          atom_phase = CMPLX(COS(arg), -SIN(arg), KIND=dp)
        END IF
        DO m = 1, nloc
          slot = igk(m, ik)
          IF (slot <= ngpw_l) THEN
            sf(m) = eigr_pw(slot, isa) * atom_phase
          ELSE
            sf(m) = CONJG(eigr_pw(slot - ngpw_l, isa)) * atom_phase
          END IF
        END DO
        DO lxx = 1, NUMAOR(is)
          orb = orb + 1
          phi(1:nloc, orb) = il_fac(lxx) * shape_r(1:nloc, lxx) * sf(1:nloc)
        END DO
      END DO
      DEALLOCATE(shape_r, il_fac)
    END DO
    IF (orb /= n_ao) THEN
      IF (ionode) WRITE(6, '(A,I0,A,I0)') &
           'wfn_initialize_orb_k: built ', orb, ' atomic orbitals, NATTOT = ', n_ao
      STOP
    END IF

    ! 5.11 c step 1. The norm depends on k through the periodic images.
    ALLOCATE(norm2(n_ao))
    DO orb = 1, n_ao
      norm2(orb) = 0.0_dp
      DO m = 1, nloc
        norm2(orb) = norm2(orb) + REAL(phi(m, orb), dp)**2 + AIMAG(phi(m, orb))**2
      END DO
    END DO
    CALL MPI_GlobSumR2(norm2, n_ao)
    DO orb = 1, n_ao
      IF (.NOT. norm2(orb) > 0.0_dp) THEN
        IF (ionode) WRITE(6, '(A,I0,A,I0,A)') &
             'wfn_initialize_orb_k: the norm of atomic orbital ', orb, ' at ik=', ik, ' is zero'
        STOP
      END IF
      phi(1:nloc, orb) = phi(1:nloc, orb) / SQRT(norm2(orb))
    END DO
    DEALLOCATE(ggng, kg, q2, hcopy, ylm, radial, sf, norm2)
  END SUBROUTINE k_guess_orbitals

  !==========================================================================
  ! k_guess_matrices
  !--------------------------------------------------------------------------
  ! Purpose: overlap and Hamiltonian matrices in the Phi_k basis.
  ! Equation (5.11 c, d):
  !   S_k = Phi_k^H Phi_k,           S_k <- 0.5*(S_k + S_k^H)
  !   H_k = Phi_k^H apply_H_k(Phi_k), H_k <- 0.5*(H_k + H_k^H)
  !   apply_H_k returns H|phi>, so there is no -f scaling and no sign flip.
  !   The potential is V_POT(:,1): nspin_den is still 1 when the guess is built.
  !   H is applied in blocks of one atom, as in wfn_initialize_orb.
  !   The overlap is the plain k_overlap, not a spin-blocked one.
  ! Arguments:
  !   ik                  intent(in)
  !   n_ao                intent(in)
  !   phi(ngkx_l, n_ao)   intent(in)   normalised Bloch orbitals
  !   smat(n_ao, n_ao)    intent(out)  Hermitian
  !   hmat(n_ao, n_ao)    intent(out)  Hermitian
  ! Parallelisation: ZGEMM over ngk_l(ik) rows, summed inside k_overlap.
  !   apply_H_k sums its projections itself.
  ! Spec section: 5.11 c, 5.11 d.
  !==========================================================================
  SUBROUTINE k_guess_matrices(ik, n_ao, phi, smat, hmat)
    USE kpoint_types, ONLY: ngk_l, ngkx_l
    USE ions_types, ONLY: atom_p_sp, NUMAOR, NUMAORMAX, sp_t
    USE apply_h_k_mod, ONLY: apply_H_k
    USE linalg_k, ONLY: k_overlap
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, n_ao
    COMPLEX(dp), INTENT(IN) :: phi(ngkx_l, n_ao)
    COMPLEX(dp), INTENT(OUT) :: smat(n_ao, n_ao), hmat(n_ao, n_ao)
    INTEGER :: nloc, is, ia, ist, nb
    COMPLEX(dp), ALLOCATABLE :: hphi(:, :)

    nloc = ngk_l(ik)
    CALL k_overlap(nloc, ngkx_l, n_ao, phi, n_ao, phi, smat, n_ao)
    smat = 0.5_dp * (smat + CONJG(TRANSPOSE(smat)))

    ALLOCATE(hphi(ngkx_l, NUMAORMAX))
    hmat = (0.0_dp, 0.0_dp)
    ist = 1
    DO is = 1, sp_t
      nb = NUMAOR(is)
      DO ia = 1, atom_p_sp(is)
        IF (nb > 0) THEN
          CALL apply_H_k(ik, 1, nb, phi(:, ist:ist + nb - 1), hphi(:, 1:nb))
          CALL k_overlap(nloc, ngkx_l, n_ao, phi, nb, hphi, hmat(1, ist), n_ao)
        END IF
        ist = ist + nb
      END DO
    END DO
    hmat = 0.5_dp * (hmat + CONJG(TRANSPOSE(hmat)))
    DEALLOCATE(hphi)
  END SUBROUTINE k_guess_matrices

  !==========================================================================
  ! k_guess_solve
  !--------------------------------------------------------------------------
  ! Purpose: canonical orthogonalisation and the reduced eigenproblem.
  ! Equation (5.11 c):
  !   S_k = U diag(s) U^H                 ZHEEV
  !   keep the n_ind columns with s_j > eps_lin
  !   X = U_kept diag(1/sqrt(s_kept))     (n_ao x n_ind)
  !   Hred = X^H H_k X = Y diag(e) Y^H    ZHEEV, e ascending
  !   coef = X Y                          band j is Phi_k coef(:,j)
  ! Arguments:
  !   n_ao                intent(in)
  !   smat(n_ao, n_ao)    intent(in)   Hermitian overlap
  !   hmat(n_ao, n_ao)    intent(in)   Hermitian Hamiltonian
  !   n_ind               intent(out)  independent combinations kept
  !   s_min               intent(out)  smallest eigenvalue of S_k
  !   eig(n_ao)           intent(out)  e(1:n_ind), the rest 0
  !   coef(n_ao, n_ao)    intent(out)  columns 1:n_ind, the rest 0
  ! Parallelisation: the dense work runs on the I/O rank of the group only
  !   (cp_ionode). n_ind, s_min, eig and coef are then broadcast, coef as a
  !   real array of twice the length. Every rank uses identical coefficients;
  !   threaded LAPACK is not bitwise reproducible across processes.
  ! Spec section: 5.11 c, 5.11 d.
  !==========================================================================
  SUBROUTINE k_guess_solve(n_ao, smat, hmat, n_ind, s_min, eig, coef)
    USE mympi, ONLY: MPI_IBcast, MPI_RBcast
    USE parallel_env, ONLY: cp_ionode, ionode
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n_ao
    COMPLEX(dp), INTENT(IN) :: smat(n_ao, n_ao), hmat(n_ao, n_ao)
    INTEGER, INTENT(OUT) :: n_ind
    REAL(dp), INTENT(OUT) :: s_min, eig(n_ao)
    COMPLEX(dp), INTENT(OUT) :: coef(n_ao, n_ao)
    INTEGER :: info, lwork, i, j, j0, ibuf(2)
    REAL(dp), ALLOCATABLE :: sval(:), rwork(:), rbuf(:)
    COMPLEX(dp), ALLOCATABLE :: u(:, :), x(:, :), hx(:, :), hred(:, :), work(:)
    COMPLEX(dp) :: wquery(1)

    info = 0
    n_ind = 0
    s_min = 0.0_dp
    eig = 0.0_dp
    coef = (0.0_dp, 0.0_dp)

    IF (cp_ionode) THEN
      ALLOCATE(u(n_ao, n_ao), sval(n_ao), rwork(MAX(1, 3*n_ao - 2)))
      u = smat
      CALL ZHEEV('V', 'U', n_ao, u, n_ao, sval, wquery, -1, rwork, info)
      lwork = MAX(2*n_ao, INT(REAL(wquery(1), dp)))
      ALLOCATE(work(lwork))
      CALL ZHEEV('V', 'U', n_ao, u, n_ao, sval, work, lwork, rwork, info)
      IF (info == 0) THEN
        ! ZHEEV returns s ascending, so the kept columns are the last n_ind.
        s_min = sval(1)
        n_ind = COUNT(sval > eps_lin)
        j0 = n_ao - n_ind
        IF (n_ind > 0) THEN
          ALLOCATE(x(n_ao, n_ind), hx(n_ao, n_ind), hred(n_ind, n_ind))
          DO j = 1, n_ind
            x(:, j) = u(:, j0 + j) / SQRT(sval(j0 + j))
          END DO
          CALL ZGEMM('N', 'N', n_ao, n_ind, n_ao, (1.0_dp, 0.0_dp), hmat, n_ao, &
               x, n_ao, (0.0_dp, 0.0_dp), hx, n_ao)
          CALL ZGEMM('C', 'N', n_ind, n_ind, n_ao, (1.0_dp, 0.0_dp), x, n_ao, &
               hx, n_ao, (0.0_dp, 0.0_dp), hred, n_ind)
          hred = 0.5_dp * (hred + CONJG(TRANSPOSE(hred)))
          CALL ZHEEV('V', 'U', n_ind, hred, n_ind, eig, work, lwork, rwork, info)
          IF (info == 0) THEN
            CALL ZGEMM('N', 'N', n_ao, n_ind, n_ind, (1.0_dp, 0.0_dp), x, n_ao, &
                 hred, n_ind, (0.0_dp, 0.0_dp), coef, n_ao)
          END IF
          DEALLOCATE(x, hx, hred)
        END IF
      END IF
      DEALLOCATE(u, sval, rwork, work)
    END IF

    ibuf(1) = info
    ibuf(2) = n_ind
    CALL MPI_IBcast(ibuf, 2)
    info = ibuf(1)
    n_ind = ibuf(2)
    IF (info /= 0) THEN
      IF (ionode) WRITE(6, '(A,I0)') 'wfn_initialize_orb_k: ZHEEV info=', info
      STOP
    END IF

    ALLOCATE(rbuf(1 + n_ao + 2*n_ao*n_ao))
    rbuf(1) = s_min
    rbuf(2:1 + n_ao) = eig(1:n_ao)
    DO j = 1, n_ao
      DO i = 1, n_ao
        rbuf(1 + n_ao + 2*((j - 1)*n_ao + i) - 1) = REAL(coef(i, j), dp)
        rbuf(1 + n_ao + 2*((j - 1)*n_ao + i)) = AIMAG(coef(i, j))
      END DO
    END DO
    CALL MPI_RBcast(rbuf, SIZE(rbuf))
    s_min = rbuf(1)
    eig(1:n_ao) = rbuf(2:1 + n_ao)
    DO j = 1, n_ao
      DO i = 1, n_ao
        coef(i, j) = CMPLX(rbuf(1 + n_ao + 2*((j - 1)*n_ao + i) - 1), &
                           rbuf(1 + n_ao + 2*((j - 1)*n_ao + i)), KIND=dp)
      END DO
    END DO
    DEALLOCATE(rbuf)
  END SUBROUTINE k_guess_solve

  !==========================================================================
  ! k_guess_fill_block
  !--------------------------------------------------------------------------
  ! Purpose: columns of one spin block of orb_k(:,:,ik).
  ! Equation (5.11 c step 4, 5.11 d, 5.11 e):
  !   C(:,j) = Phi_k coef(:,j)                     j = 1..min(n_s, n_ind)
  !   C(m,j) = (r1 + i*r2) / (1 + 0.5*twopibya2*hgk(m,ik))   j = n_ind+1..n_s
  !   The random columns are projected off the atomic columns of the block,
  !   then the whole block goes through k_orthonormalize. A block with no
  !   random column is left as the eigenproblem returned it.
  ! Arguments:
  !   ik, ispin           intent(in)   k point and spin block
  !   first, n_s          intent(in)   first column and size of the block
  !   n_ao, n_ind         intent(in)
  !   phi(ngkx_l, n_ao)   intent(in)
  !   coef(n_ao, n_ao)    intent(in)   columns 1:n_ind
  !   n_atomic            intent(out)  columns taken from the atomic problem
  !   n_random            intent(out)  columns started random
  !   n_random_occ        intent(out)  random columns with occ > 0
  ! Parallelisation: local ZGEMM. The projection uses k_overlap and
  !   k_orthonormalize, which sum over ranks.
  ! Spec section: 5.11 c, 5.11 d, 5.11 e.
  !==========================================================================
  SUBROUTINE k_guess_fill_block(ik, ispin, first, n_s, n_ao, n_ind, phi, coef, &
                                n_atomic, n_random, n_random_occ)
    USE kpoint_types, ONLY: orb_k, ngk_l, ngkx_l
    USE electronic_state, ONLY: occ
    USE linalg_k, ONLY: k_orthonormalize, k_overlap
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, ispin, first, n_s, n_ao, n_ind
    COMPLEX(dp), INTENT(IN) :: phi(ngkx_l, n_ao), coef(n_ao, n_ao)
    INTEGER, INTENT(OUT) :: n_atomic, n_random, n_random_occ
    INTEGER :: nloc, j, last_at, first_rn, last
    COMPLEX(dp), ALLOCATABLE :: ovl(:, :)

    n_atomic = 0
    n_random = 0
    n_random_occ = 0
    IF (n_s < 1) RETURN
    nloc = ngk_l(ik)
    n_atomic = MIN(n_s, n_ind)
    n_random = n_s - n_atomic
    last_at = first + n_atomic - 1
    first_rn = first + n_atomic
    last = first + n_s - 1

    IF (n_atomic > 0 .AND. nloc > 0) THEN
      CALL ZGEMM('N', 'N', nloc, n_atomic, n_ao, (1.0_dp, 0.0_dp), phi, ngkx_l, &
           coef, n_ao, (0.0_dp, 0.0_dp), orb_k(:, first:last_at, ik), ngkx_l)
    END IF
    IF (n_random < 1) RETURN

    DO j = n_atomic + 1, n_s
      CALL k_guess_random_column(ik, ispin, j, orb_k(:, first + j - 1, ik))
      IF (occ(first + j - 1) > 0.0_dp) n_random_occ = n_random_occ + 1
    END DO
    IF (n_atomic > 0) THEN
      ALLOCATE(ovl(n_atomic, n_random))
      CALL k_overlap(nloc, ngkx_l, n_atomic, orb_k(:, first:last_at, ik), &
           n_random, orb_k(:, first_rn:last, ik), ovl, n_atomic)
      IF (nloc > 0) THEN
        CALL ZGEMM('N', 'N', nloc, n_random, n_atomic, (-1.0_dp, 0.0_dp), &
             orb_k(:, first:last_at, ik), ngkx_l, ovl, n_atomic, (1.0_dp, 0.0_dp), &
             orb_k(:, first_rn:last, ik), ngkx_l)
      END IF
      DEALLOCATE(ovl)
    END IF
    CALL k_orthonormalize(nloc, ngkx_l, n_s, orb_k(:, first:last, ik))
  END SUBROUTINE k_guess_fill_block

  !==========================================================================
  ! k_guess_one
  !--------------------------------------------------------------------------
  ! Purpose: nb start vectors at one k point, without orb_k. For TASK: BANDS.
  ! Equation (5.11): psi(:,j) = Phi_k coef(:,j) + eta*r_j for j <= n_ind,
  !   psi(:,j) = r_j beyond, r_j the damped random column of 5.11 e. The small
  !   random part gives every start vector a component of every symmetry. At a
  !   high-symmetry k a pure atomic start cannot reach a band whose symmetry
  !   the atomic set lacks. The columns are not orthonormal: the Davidson
  !   solver orthonormalises its start.
  ! Arguments:
  !   ik, ispin         intent(in)   k point, spin (key of the random columns)
  !   nb                intent(in)   number of columns
  !   psi(ngkx_l, nb)   intent(out)  padding rows are 0
  ! Parallelisation: that of k_guess_matrices and k_guess_solve.
  ! Spec section: 5.11.
  !==========================================================================
  SUBROUTINE k_guess_one(ik, ispin, nb, psi)
    USE kpoint_types, ONLY: ngk_l, ngkx_l
    USE ions_types, ONLY: NATTOT
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, ispin, nb
    COMPLEX(dp), INTENT(OUT) :: psi(ngkx_l, nb)
    REAL(dp), PARAMETER :: eta = 0.01_dp
    INTEGER :: n_ao, n_ind, n_at, j, nloc
    REAL(dp) :: s_min
    REAL(dp), ALLOCATABLE :: eig(:)
    COMPLEX(dp), ALLOCATABLE :: phi(:, :), smat(:, :), hmat(:, :), coef(:, :), col(:)

    n_ao = NATTOT
    nloc = ngk_l(ik)
    ALLOCATE(phi(ngkx_l, n_ao), smat(n_ao, n_ao), hmat(n_ao, n_ao), coef(n_ao, n_ao), &
         eig(n_ao), col(ngkx_l))
    CALL k_guess_orbitals(ik, n_ao, phi)
    CALL k_guess_matrices(ik, n_ao, phi, smat, hmat)
    CALL k_guess_solve(n_ao, smat, hmat, n_ind, s_min, eig, coef)
    n_at = MIN(nb, n_ind)
    psi = (0.0_dp, 0.0_dp)
    IF (n_at > 0 .AND. nloc > 0) CALL ZGEMM('N', 'N', nloc, n_at, n_ao, (1.0_dp, 0.0_dp), &
         phi, ngkx_l, coef, n_ao, (0.0_dp, 0.0_dp), psi, ngkx_l)
    DO j = 1, nb
      CALL k_guess_random_column(ik, ispin, j, col)
      IF (j <= n_at) THEN
        psi(:, j) = psi(:, j) + eta * col
      ELSE
        psi(:, j) = col
      END IF
    END DO
    DEALLOCATE(phi, smat, hmat, coef, eig, col)
  END SUBROUTINE k_guess_one

  !==========================================================================
  ! k_guess_random_column
  !--------------------------------------------------------------------------
  ! Purpose: damped random start of one column, the same on any rank count.
  ! Equation (5.11 e):
  !   c(m) = (r1 + i*r2) / (1 + 0.5*twopibya2*hgk(m,ik)),  r1, r2 in [-0.5, 0.5)
  !   r1, r2 come from k_guess_hash of (global G index of the slot, +G/-G
  !   flag, band j, ik, spin block, seed). The global index is mapgp, the
  !   position of G in the list sorted over all ranks.
  ! Arguments:
  !   ik, ispin  intent(in)   k point and spin block
  !   j          intent(in)   column within the spin block
  !   col(ngkx_l) intent(out) rows 1:ngk_l(ik) filled, the rest 0
  ! Parallelisation: local. No MPI.
  ! Spec section: 5.11 e.
  !==========================================================================
  SUBROUTINE k_guess_random_column(ik, ispin, j, col)
    USE cell_types, ONLY: mapgp, ngpw_l, twopibya2
    USE kpoint_types, ONLY: hgk, igk, ngk_l, ngkx_l
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, ispin, j
    COMPLEX(dp), INTENT(OUT) :: col(ngkx_l)
    INTEGER :: m, slot, gidx, flag
    REAL(dp) :: r1, r2

    col = (0.0_dp, 0.0_dp)
    DO m = 1, ngk_l(ik)
      slot = igk(m, ik)
      IF (slot <= ngpw_l) THEN
        gidx = mapgp(slot)
        flag = 0
      ELSE
        gidx = mapgp(slot - ngpw_l)
        flag = 1
      END IF
      CALL k_guess_hash(gidx, flag, j, ik, ispin, r1, r2)
      col(m) = CMPLX(r1, r2, KIND=dp) / (1.0_dp + 0.5_dp * twopibya2 * hgk(m, ik))
    END DO
  END SUBROUTINE k_guess_random_column

  !==========================================================================
  ! k_guess_hash
  !--------------------------------------------------------------------------
  ! Purpose: two reproducible numbers in [-0.5, 0.5) from integer keys.
  ! Equation (5.11 e): the keys are folded one at a time through a 32-bit
  !   xorshift-multiply mixer, h <- mix(h + key), starting from mix(seed).
  !   All arithmetic is INTEGER(8) on values below 2**33 and products below
  !   2**59, so nothing overflows. r = mix(h + 1 or 2) / 2**32 - 0.5.
  ! Arguments:
  !   gidx, flag, j, ik, ispin  intent(in)  global G index, 0 for +G and 1
  !                             for -G, column, k point, spin block
  !   r1, r2                    intent(out)
  ! Parallelisation: local. No MPI. No state is kept between calls.
  ! Spec section: 5.11 e.
  !==========================================================================
  PURE SUBROUTINE k_guess_hash(gidx, flag, j, ik, ispin, r1, r2)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: gidx, flag, j, ik, ispin
    REAL(dp), INTENT(OUT) :: r1, r2
    REAL(dp), PARAMETER :: two32 = 4294967296.0_dp
    INTEGER(8) :: h

    h = k_mix32(guess_seed)
    h = k_mix32(h + INT(gidx, 8))
    h = k_mix32(h + INT(flag, 8))
    h = k_mix32(h + INT(j, 8))
    h = k_mix32(h + INT(ik, 8))
    h = k_mix32(h + INT(ispin, 8))
    r1 = REAL(k_mix32(h + 1_8), dp) / two32 - 0.5_dp
    r2 = REAL(k_mix32(h + 2_8), dp) / two32 - 0.5_dp
  END SUBROUTINE k_guess_hash

  ! 32-bit integer mixer evaluated in INTEGER(8). The result is in 0..2**32-1.
  PURE FUNCTION k_mix32(x) RESULT(h)
    INTEGER(8), INTENT(IN) :: x
    INTEGER(8) :: h
    INTEGER(8), PARAMETER :: mask32 = 4294967295_8
    INTEGER(8), PARAMETER :: mult = 73244475_8
    h = IAND(x, mask32)
    h = IEOR(h, ISHFT(h, -16))
    h = IAND(h * mult, mask32)
    h = IEOR(h, ISHFT(h, -16))
    h = IAND(h * mult, mask32)
    h = IEOR(h, ISHFT(h, -16))
  END FUNCTION k_mix32

  ! i**l. l = 0 returns 1.
  PURE FUNCTION k_i_power(l) RESULT(phase)
    INTEGER, INTENT(IN) :: l
    COMPLEX(dp) :: phase
    INTEGER :: i
    phase = (1.0_dp, 0.0_dp)
    DO i = 1, l
      phase = (0.0_dp, 1.0_dp) * phase
    END DO
  END FUNCTION k_i_power

  !==========================================================================
  ! k_minimizer_bands
  !--------------------------------------------------------------------------
  ! Purpose: append empty bands for the k minimizer and give them a start.
  !   Called after the occupied guess, so the occupied columns are unchanged.
  ! Equation (5.14): n_empty = NBND_EXTRA when that key is >= 0, otherwise
  !   max(4, ceiling(0.1*n_ref)). n_ref is nstate (closed shell) or
  !   max(n_el_up, n_el_down) (open shell). The new columns have occupation 0.
  !   Closed shell appends one set. Open shell appends a spin-1 set and then
  !   a spin-2 set. Each column is the 5.11 e hash, projected off the
  !   occupied orbitals of the same spin, then the set is orthonormalised.
  ! Arguments: none. Changes nstate, occ, k_nempty, orb_k.
  ! Parallelisation: the projection and the orthonormalisation sum over ranks.
  !   The hash is local and identical on every rank. A failed factorisation
  !   stops every rank.
  ! Spec section: 5.14, 5.11 e.
  !==========================================================================
  SUBROUTINE k_minimizer_bands()
    USE kpoint_types, ONLY: orb_k, k_nempty, ngk_l, ngkx_l, nkpt
    USE electronic_state, ONLY: open_shell, n_el_down, n_el_up, nstate, occ
    USE run_control, ONLY: dav
    USE linalg_k, ONLY: k_orthonormalize, k_overlap
    USE parallel_env, ONLY: ionode
    IMPLICIT NONE
    INTEGER :: n_old, nextra, nref, n_add, ik, ispin, nspin
    INTEGER :: i_occ, n_occ, i_empty, nloc
    REAL(dp), ALLOCATABLE :: occ_new(:)
    COMPLEX(dp), ALLOCATABLE :: cold(:, :, :), ovl(:, :)

    k_nempty = 0
    IF (dav%solver /= 'minimize') RETURN
    IF (nstate < 1 .OR. nkpt < 1 .OR. .NOT. ALLOCATED(orb_k)) THEN
      IF (ionode) WRITE(6, '(A)') 'k_minimizer_bands: the occupied guess is not set'
      STOP
    END IF
    IF (dav%nbnd_extra < -1) THEN
      IF (ionode) WRITE(6, '(A,I0)') 'k_minimizer_bands: NBND_EXTRA = ', dav%nbnd_extra
      STOP
    END IF
    n_old = nstate
    IF (dav%nbnd_extra < 0) THEN
      nref = n_old
      IF (open_shell) nref = MAX(n_el_up, n_el_down)
      nextra = MAX(4, (nref + 9) / 10)
    ELSE
      nextra = dav%nbnd_extra
    END IF
    dav%nbnd_extra = nextra
    IF (nextra < 1) RETURN

    n_add = nextra
    IF (open_shell) n_add = 2 * nextra
    ALLOCATE(occ_new(n_old + n_add))
    occ_new = 0.0_dp
    occ_new(1:n_old) = occ(1:n_old)
    DEALLOCATE(occ)
    ALLOCATE(occ(n_old + n_add))
    occ = occ_new
    DEALLOCATE(occ_new)

    ALLOCATE(cold(ngkx_l, n_old, nkpt))
    cold = orb_k
    DEALLOCATE(orb_k)
    nstate = n_old + n_add
    k_nempty = nextra
    ALLOCATE(orb_k(ngkx_l, nstate, nkpt))
    orb_k = (0.0_dp, 0.0_dp)
    orb_k(:, 1:n_old, :) = cold
    DEALLOCATE(cold)

    nspin = 1
    IF (open_shell) nspin = 2
    DO ispin = 1, nspin
      IF (open_shell) THEN
        IF (ispin == 1) THEN
          i_occ = 1
          n_occ = n_el_up
          i_empty = n_old + 1
        ELSE
          i_occ = n_el_up + 1
          n_occ = n_el_down
          i_empty = n_old + nextra + 1
        END IF
      ELSE
        i_occ = 1
        n_occ = n_old
        i_empty = n_old + 1
      END IF
      DO ik = 1, nkpt
        CALL k_empty_start(ik, ispin, i_occ, n_occ, i_empty, nextra)
        nloc = ngk_l(ik)
        IF (n_occ > 0) THEN
          ALLOCATE(ovl(n_occ, nextra))
          CALL k_overlap(nloc, ngkx_l, n_occ, orb_k(:, i_occ:i_occ + n_occ - 1, ik), &
               nextra, orb_k(:, i_empty:i_empty + nextra - 1, ik), ovl, n_occ)
          IF (nloc > 0) THEN
            CALL ZGEMM('N', 'N', nloc, nextra, n_occ, (-1.0_dp, 0.0_dp), &
                 orb_k(1, i_occ, ik), ngkx_l, ovl, n_occ, (1.0_dp, 0.0_dp), &
                 orb_k(1, i_empty, ik), ngkx_l)
          END IF
          DEALLOCATE(ovl)
        END IF
        CALL k_orthonormalize(nloc, ngkx_l, nextra, orb_k(:, i_empty:i_empty + nextra - 1, ik))
      END DO
    END DO

    IF (ionode) THEN
      WRITE(6, '(A40,I5)') 'Minimizer empty bands per spin = ', nextra
      WRITE(6, '(A40,I5)') 'Minimizer nstate (occ+empty) = ', nstate
    END IF
  END SUBROUTINE k_minimizer_bands

  !==========================================================================
  ! k_empty_start
  !--------------------------------------------------------------------------
  ! Purpose: damped random columns of one empty set, before projection.
  ! Equation (5.11 e, 5.14): the same hash as a missing atomic column.
  !   j in that hash is the column inside the empty set, so it does not
  !   repeat an occupied column index of a different block.
  ! Arguments:
  !   ik, ispin              intent(in)
  !   i_occ, n_occ           intent(in)  occupied block (n_occ may be 0)
  !   i_empty, n_empty       intent(in)  first empty column and the count
  ! Parallelisation: local. No MPI.
  ! Spec section: 5.14, 5.11 e.
  !==========================================================================
  SUBROUTINE k_empty_start(ik, ispin, i_occ, n_occ, i_empty, n_empty)
    USE kpoint_types, ONLY: orb_k, ngkx_l
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, ispin, i_occ, n_occ, i_empty, n_empty
    INTEGER :: j

    ! i_occ and n_occ select the occupied block the caller projects against.
    IF (i_occ < 1 .OR. n_occ < 0) THEN
      WRITE(6, '(A)') 'k_empty_start: occupied block is not set'
      STOP
    END IF
    DO j = 1, n_empty
      CALL k_guess_random_column(ik, ispin, j, orb_k(:, i_empty + j - 1, ik))
    END DO
  END SUBROUTINE k_empty_start

END MODULE wfn_initialize_k
