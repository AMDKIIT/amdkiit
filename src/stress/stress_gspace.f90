! -----------------------------------------------------------------------------
! Stress of the terms that are sums over G vectors or ion pairs.
!
! Notation: G in bohr**-1 (twopibya*gvec). d|G|**2/d eps(a,b) = -2 G_a G_b.
!   Each routine returns dE/d eps(a,b), not divided by the volume.
!
! Called from: stress_total (stress).
! Plan: doc/plans/CELL_OPT_PLAN.md, section 5.
! -----------------------------------------------------------------------------
MODULE stress_gspace
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: stress_kinetic, stress_hartree, stress_ewald, stress_local

CONTAINS

  SUBROUTINE sum_stress(st)
    USE mympi, ONLY: MPI_GlobSumR2
    REAL(KIND=dp), INTENT(INOUT) :: st(3, 3)
    CALL MPI_GlobSumR2(st, 9)
  END SUBROUTINE sum_stress

  !==========================================================================
  ! stress_kinetic
  !--------------------------------------------------------------------------
  ! Equation: - sum_n f_n sum_G |c_n(G)|**2 G_a G_b
  !   Gamma stores one half sphere and e_ke sums that half without a factor 2,
  !   so the stress uses the same sum.
  !   k points: e_ke_k has a factor 1/2 and both halves, and q = k+G.
  ! Counterpart of e_ke and e_ke_k.
  ! Parallelisation: sum over the CP group, then over the k pools.
  !==========================================================================
  SUBROUTINE stress_kinetic(st)
    USE cell_types, ONLY: gamma_point, gvec, ngpw_l, twopibya2
    USE electronic_state, ONLY: nstate, occ, orb
    USE kpoint_types, ONLY: igk, ngk_l, nkpt, orb_k, wk, xk
    USE kpoints, ONLY: k_pool_owns
    USE mympi, ONLY: MPI_GlobSumR2s
    USE parallel_env, ONLY: cp_inter_grp, n_cp_grps
    REAL(KIND=dp), INTENT(OUT) :: st(3, 3)
    INTEGER :: ia, ib, ig, n, ik, m, slot
    REAL(KIND=dp) :: w, q(3), gv(3)

    st = 0.0_dp
    IF (gamma_point) THEN
      DO n = 1, nstate
        DO ig = 1, ngpw_l
          w = occ(n) * REAL(CONJG(orb(ig, n)) * orb(ig, n), dp)
          DO ib = 1, 3
            DO ia = 1, 3
              st(ia, ib) = st(ia, ib) - 2.0_dp * twopibya2 * w * gvec(ia, ig) * gvec(ib, ig)
            END DO
          END DO
        END DO
      END DO
      CALL sum_stress(st)
      RETURN
    END IF

    DO ik = 1, nkpt
      IF (n_cp_grps > 1) THEN
        IF (.NOT. k_pool_owns(ik)) CYCLE
      END IF
      DO n = 1, nstate
        DO m = 1, ngk_l(ik)
          slot = igk(m, ik)
          IF (slot <= ngpw_l) THEN
            gv = gvec(:, slot)
          ELSE
            gv = -gvec(:, slot - ngpw_l)
          END IF
          q = xk(:, ik) + gv
          w = wk(ik) * occ(n) * REAL(CONJG(orb_k(m, n, ik)) * orb_k(m, n, ik), dp)
          DO ib = 1, 3
            DO ia = 1, 3
              st(ia, ib) = st(ia, ib) - twopibya2 * w * q(ia) * q(ib)
            END DO
          END DO
        END DO
      END DO
    END DO
    CALL sum_stress(st)
    IF (n_cp_grps > 1) THEN
      DO ib = 1, 3
        DO ia = 1, 3
          CALL MPI_GlobSumR2s(st(ia, ib), cp_inter_grp)
        END DO
      END DO
    END IF
  END SUBROUTINE stress_kinetic

  !==========================================================================
  ! stress_hartree
  !--------------------------------------------------------------------------
  ! E_H = Omega * sum_half,G/=0 (4 pi/|G|**2) |rho_t|**2, rho_t = rho + rho_ion.
  ! At fixed coefficients rho and rho_ion both scale as 1/Omega, and the
  ! structure factor is unchanged, so the explicit volume gives -delta_ab E_H.
  ! The rest is the change of |G| and of the Gaussian ion charge:
  !   Omega sum (4 pi/G**2) G_a G_b *
  !     [ 2 |rho_t|**2 / G**2 + raggio**2 Re(conj(rho_t) rho_ion) ]
  ! Counterpart of e_hartree. The ion self-energy does not depend on the cell.
  !==========================================================================
  SUBROUTINE stress_hartree(st)
    USE cell_types, ONLY: cell_volume, g0_stat, gvec, hg, ngrho_l, twopibya, twopibya2
    USE constants, ONLY: fourpi
    USE electronic_state, ONLY: rho_g
    USE ions_types, ONLY: eigrxrhos, raggio
    USE mympi, ONLY: MPI_GlobSumR2s
    REAL(KIND=dp), INTENT(OUT) :: st(3, 3)
    INTEGER :: ia, ib, ig, ig1
    REAL(KIND=dp) :: eh_sum, g2, ga, gb, v, rho2, ion_term
    COMPLEX(KIND=dp) :: rhot, rhoi

    st = 0.0_dp
    eh_sum = 0.0_dp
    ig1 = 1
    IF (g0_stat) ig1 = 2
    DO ig = ig1, ngrho_l
      g2 = twopibya2 * hg(ig)
      IF (g2 <= 1.0e-16_dp) CYCLE
      v = fourpi / g2
      rhot = rho_g(ig, 1) + eigrxrhos(ig)
      rhoi = eigrxrhos(ig)
      rho2 = REAL(rhot * CONJG(rhot), dp)
      ion_term = REAL(CONJG(rhot) * rhoi, dp)
      eh_sum = eh_sum + v * rho2
      DO ib = 1, 3
        DO ia = 1, 3
          ga = twopibya * gvec(ia, ig)
          gb = twopibya * gvec(ib, ig)
          st(ia, ib) = st(ia, ib) + cell_volume * v * ga * gb * &
               (2.0_dp * rho2 / g2 + raggio * raggio * ion_term)
        END DO
      END DO
    END DO
    CALL sum_stress(st)
    CALL MPI_GlobSumR2s(eh_sum)
    ! Volume term once, after the G sum. E_H = Re(eh)*Omega and eh is eh_sum.
    DO ia = 1, 3
      st(ia, ia) = st(ia, ia) - eh_sum * cell_volume
    END DO
  END SUBROUTINE stress_hartree

  !==========================================================================
  ! stress_ewald
  !--------------------------------------------------------------------------
  ! Equation: - sum_pairs REPAND * r_a r_b
  !   REPAND is the factor of the pair force in e_sr, r the image distance.
  ! Counterpart of e_sr, same loops and image shells.
  !==========================================================================
  SUBROUTINE stress_ewald(st)
    USE cell_types, ONLY: a_cell, a_lattice, nlp, symmetry
    USE constants, ONLY: pi
    USE ions_types, ONLY: atom_p_sp, atco, iatpe, raggio, sp_t, zv
    USE parallel_env, ONLY: icpu
    USE mympi, ONLY: MPI_GlobSumR2
    REAL(KIND=dp), INTENT(OUT) :: st(3, 3)
    REAL(KIND=dp), PARAMETER :: argmax = 20.0_dp
    REAL(KIND=dp) :: rxlm1, rxlm2, rxlm3, zv2, rckj, erre2, rlm, arg
    REAL(KIND=dp) :: esrtzero, addesr, addpre, repand
    REAL(KIND=dp) :: xlm, ylm, zlm, xlm_p, ylm_p, zlm_p
    INTEGER :: k, j, l, m, lax, inf, ix, iy, iz, ishft, iat
    LOGICAL :: tzero

    st = 0.0_dp
    rckj = SQRT(raggio * raggio + raggio * raggio)
    ! iat is the offset of species k in the flat atom list. e_sr advances it
    ! once per species, after every pair that starts on that species.
    iat = 0
    DO k = 1, sp_t
      DO j = k, sp_t
        zv2 = zv(k) * zv(j)
        IF (ABS(zv2) < 1.0e-10_dp) CYCLE
        lax = atom_p_sp(k)
        DO l = 1, lax
          IF (iatpe(iat + l) /= icpu) CYCLE
          inf = 1
          IF (k == j) inf = l
          DO m = inf, atom_p_sp(j)
            IF (l == m .AND. k == j) THEN
              xlm = 0.0_dp
              ylm = 0.0_dp
              zlm = 0.0_dp
              tzero = .TRUE.
            ELSE
              tzero = .FALSE.
              xlm_p = atco(1, l, k) - atco(1, m, j)
              ylm_p = atco(2, l, k) - atco(2, m, j)
              zlm_p = atco(3, l, k) - atco(3, m, j)
              CALL apply_pbc(xlm_p, ylm_p, zlm_p, xlm, ylm, zlm, 1, a_lattice, symmetry)
            END IF
            DO ix = -nlp, nlp
              DO iy = -nlp, nlp
                DO iz = -nlp, nlp
                  ishft = ix * ix + iy * iy + iz * iz
                  IF (.NOT. (tzero .AND. ishft == 0)) THEN
                    rxlm1 = xlm + ix * a_cell(1, 1) + iy * a_cell(1, 2) + iz * a_cell(1, 3)
                    rxlm2 = ylm + ix * a_cell(2, 1) + iy * a_cell(2, 2) + iz * a_cell(2, 3)
                    rxlm3 = zlm + ix * a_cell(3, 1) + iy * a_cell(3, 2) + iz * a_cell(3, 3)
                    erre2 = rxlm1 * rxlm1 + rxlm2 * rxlm2 + rxlm3 * rxlm3
                    rlm = SQRT(erre2)
                    arg = rlm / rckj
                    IF (arg <= argmax) THEN
                      IF (tzero) THEN
                        esrtzero = 0.5_dp
                      ELSE
                        esrtzero = 1.0_dp
                      END IF
                      addesr = zv2 * ERFC(arg) / rlm
                      addpre = (2.0_dp * zv2 / SQRT(pi)) * EXP(-arg * arg) / rckj
                      repand = esrtzero * (addesr + addpre) / erre2
                      st(1, 1) = st(1, 1) - repand * rxlm1 * rxlm1
                      st(1, 2) = st(1, 2) - repand * rxlm1 * rxlm2
                      st(1, 3) = st(1, 3) - repand * rxlm1 * rxlm3
                      st(2, 1) = st(2, 1) - repand * rxlm2 * rxlm1
                      st(2, 2) = st(2, 2) - repand * rxlm2 * rxlm2
                      st(2, 3) = st(2, 3) - repand * rxlm2 * rxlm3
                      st(3, 1) = st(3, 1) - repand * rxlm3 * rxlm1
                      st(3, 2) = st(3, 2) - repand * rxlm3 * rxlm2
                      st(3, 3) = st(3, 3) - repand * rxlm3 * rxlm3
                    END IF
                  END IF
                END DO
              END DO
            END DO
          END DO
        END DO
      END DO
      iat = iat + atom_p_sp(k)
    END DO
    CALL MPI_GlobSumR2(st, 9)
  END SUBROUTINE stress_ewald

  !==========================================================================
  ! stress_local
  !--------------------------------------------------------------------------
  ! E_loc = 2 Omega Re sum_half V(G) conj(rho(G)), V = eigrxvps.
  ! V and rho both scale as 1/Omega, so the volume term is -delta_ab E_loc.
  ! vps is a spline in hg = |gvec|**2, and local_vloc_deriv returns dvps/dhg.
  ! d hg/d eps(a,b) = -2 g_a g_b, and the energy carries the factor 2, so
  !   dE/d eps(a,b) = -4 Omega sum_G Re[ dV/dhg conj(rho) ] g_a g_b
  ! over the half sphere without G = 0.
  ! Works for KB (.psp) and UPF files: both fill vps.
  !==========================================================================
  SUBROUTINE stress_local(st)
    USE cell_types, ONLY: cell_volume, g0_stat, gvec, ngrho_l
    USE electronic_state, ONLY: rho_g
    USE exp_igr, ONLY: local_vloc_deriv
    USE ions_types, ONLY: atom_p_sp, eigr, eigrxvps, sp_t
    USE mympi, ONLY: MPI_GlobSumC2s
    REAL(KIND=dp), INTENT(OUT) :: st(3, 3)
    REAL(KIND=dp), ALLOCATABLE :: dvps(:, :)
    INTEGER :: ia, ib, ig, ig1, is, isa, isa0
    REAL(KIND=dp) :: term, el_re
    COMPLEX(KIND=dp) :: sf, ds, el

    st = 0.0_dp
    ALLOCATE(dvps(sp_t, ngrho_l))
    CALL local_vloc_deriv(dvps)

    ! Same half-sphere sum as pp_energy, so the volume term matches E_loc.
    el = (0.0_dp, 0.0_dp)
    ig1 = 1
    IF (g0_stat) THEN
      el = 0.5_dp * eigrxvps(1) * CONJG(rho_g(1, 1))
      ig1 = 2
    END IF
    DO ig = ig1, ngrho_l
      el = el + eigrxvps(ig) * CONJG(rho_g(ig, 1))
    END DO
    CALL MPI_GlobSumC2s(el)
    el_re = 2.0_dp * REAL(el, dp) * cell_volume

    DO ig = ig1, ngrho_l
      ds = (0.0_dp, 0.0_dp)
      isa0 = 0
      DO is = 1, sp_t
        sf = (0.0_dp, 0.0_dp)
        DO isa = 1, atom_p_sp(is)
          sf = sf + eigr(ig, isa0 + isa)
        END DO
        ds = ds + dvps(is, ig) * sf
        isa0 = isa0 + atom_p_sp(is)
      END DO
      term = REAL(ds, dp) * REAL(rho_g(ig, 1), dp) + AIMAG(ds) * AIMAG(rho_g(ig, 1))
      DO ib = 1, 3
        DO ia = 1, 3
          st(ia, ib) = st(ia, ib) - 4.0_dp * cell_volume * term * gvec(ia, ig) * gvec(ib, ig)
        END DO
      END DO
    END DO
    DEALLOCATE(dvps)
    CALL sum_stress(st)
    DO ia = 1, 3
      st(ia, ia) = st(ia, ia) - el_re
    END DO
  END SUBROUTINE stress_local

END MODULE stress_gspace
