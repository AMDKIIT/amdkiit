! -----------------------------------------------------------------------------
! Nonlinear core correction (NLCC), plan docs/nlcc/NLCC_PLAN.md sections 2 and 4.
!
! Purpose
!   Core density of the cell, rho_c(r), from UPF PP_NLCC. It is added only
!   inside cal_vpot_ex. Hartree, local and nonlocal PP, exact exchange, ACE,
!   kinetic and Ewald do not see it.
!
! Public
!   nlcc_form_factor    rho_c,s(G) once per cell
!   nlcc_density_update rho_c(r) whenever the structure factors change
!   nlcc_forces         Hellmann-Feynman force from rho_c (phase N2)
!   rho_c_r             real-space core density, length nnr1
!   vxc_r               V_xc on the real grid, for the N2 force
!
! Spec: NLCC_PLAN.md sections 2, 4 (dorb, C3, C4).
! -----------------------------------------------------------------------------
MODULE nlcc
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: nlcc_form_factor, nlcc_density_update, nlcc_forces
  PUBLIC :: rho_c_r, vxc_r, nlcc_form_deriv

  REAL(KIND=dp), ALLOCATABLE :: rho_c_r(:)
  REAL(KIND=dp), ALLOCATABLE :: vxc_r(:,:)
  REAL(KIND=dp), ALLOCATABLE :: rhoc_form(:,:)

CONTAINS

  !==========================================================================
  ! nlcc_form_factor
  !--------------------------------------------------------------------------
  ! Purpose: spherical form factor of each species that carries PP_NLCC.
  ! Equation (section 2): rho_c,s(G) = (4*pi/Omega) * integral r**2
  !   * rho_c,s(r) * j0(|G| r) dr, j0(x) = sin(x)/x.
  !   Same Simpson rule, spline grid and 1/Omega factor as form_factor_upf.
  !   No erf term: this is a density, not a local potential.
  ! Arguments: none. Reads rr, rw, meshv, upf_rhoc. Writes rhoc_form.
  ! Parallelisation: every rank reads the same file and builds the same
  !   form factor. No reduction.
  ! Spec section: NLCC_PLAN.md section 2 and dorb.
  !==========================================================================
  SUBROUTINE nlcc_form_factor()
    USE max_parameter_pp, ONLY: nspln, splnmax
    USE cell_types, ONLY: cell_volume, Gcutoff, hg, ngrho_l, twopibya
    USE cell_opt_types, ONLY: radial_g_margin
    USE ions_types, ONLY: any_nlcc, meshv, rr, rw, sp_t, upf_nlcc_on, upf_rhoc
    USE constants, ONLY: fourpi
    USE math
    IMPLICIT NONE
    INTEGER :: is, ir, il, ig
    REAL(KIND=dp) :: fint(splnmax), dfint(splnmax)
    REAL(KIND=dp) :: xrg, flx, gtab
    REAL(KIND=dp), ALLOCATABLE :: voo(:), vo(:), ggnh(:)

    IF (.NOT. any_nlcc) RETURN
    IF (ALLOCATED(rhoc_form)) DEALLOCATE(rhoc_form)
    ALLOCATE(rhoc_form(sp_t, ngrho_l))
    rhoc_form = 0.0_dp
    ALLOCATE(voo(nspln), vo(ngrho_l), ggnh(nspln))

    gtab = Gcutoff%rho * radial_g_margin
    DO il = 1, nspln
      ggnh(il) = (il - 1) * (gtab / DBLE(nspln - 1))
    END DO

    DO is = 1, sp_t
      IF (.NOT. upf_nlcc_on(is)) CYCLE
      fint = 0.0_dp
      DO ir = 1, meshv(is)
        fint(ir) = rr(ir, is) * rr(ir, is) * upf_rhoc(ir, is)
      END DO
      DO il = 1, nspln
        IF ((SQRT(ggnh(il)) * twopibya) > 1.0e-6_dp) THEN
          DO ir = 1, meshv(is)
            xrg = rr(ir, is) * SQRT(ggnh(il)) * twopibya
            IF (xrg > 1.0e-12_dp) THEN
              dfint(ir) = fint(ir) * SIN(xrg) / xrg * rw(ir, is)
            ELSE
              dfint(ir) = fint(ir) * rw(ir, is)
            END IF
          END DO
        ELSE
          DO ir = 1, meshv(is)
            dfint(ir) = fint(ir) * rw(ir, is)
          END DO
        END IF
        CALL simpsn(meshv(is), dfint(1), flx)
        voo(il) = fourpi * flx
      END DO
      vo = 0.0_dp
      CALL spline_inter(nspln, ggnh, voo, hg(1), vo(1), ngrho_l)
      DO ig = 1, ngrho_l
        rhoc_form(is, ig) = vo(ig) / cell_volume
      END DO
    END DO
    DEALLOCATE(voo, vo, ggnh)
  END SUBROUTINE nlcc_form_factor

  ! d rhoc_form(is,ig) / d hg(ig). The form factor already contains 1/Omega.
  SUBROUTINE nlcc_form_deriv(dform)
    USE max_parameter_pp, ONLY: nspln, splnmax
    USE cell_types, ONLY: cell_volume, Gcutoff, hg, ngrho_l, twopibya
    USE cell_opt_types, ONLY: radial_g_margin
    USE ions_types, ONLY: any_nlcc, meshv, rr, rw, sp_t, upf_nlcc_on, upf_rhoc
    USE constants, ONLY: fourpi
    USE math
    REAL(KIND=dp), INTENT(OUT) :: dform(sp_t, ngrho_l)
    INTEGER :: is, ir, il, ig
    REAL(KIND=dp) :: fint(splnmax), dfint(splnmax)
    REAL(KIND=dp) :: xrg, flx, gtab
    REAL(KIND=dp), ALLOCATABLE :: voo(:), vo(:), dvo(:), ggnh(:)

    dform = 0.0_dp
    IF (.NOT. any_nlcc) RETURN
    ALLOCATE(voo(nspln), vo(ngrho_l), dvo(ngrho_l), ggnh(nspln))
    gtab = Gcutoff%rho * radial_g_margin
    DO il = 1, nspln
      ggnh(il) = (il - 1) * (gtab / DBLE(nspln - 1))
    END DO
    DO is = 1, sp_t
      IF (.NOT. upf_nlcc_on(is)) CYCLE
      fint = 0.0_dp
      DO ir = 1, meshv(is)
        fint(ir) = rr(ir, is) * rr(ir, is) * upf_rhoc(ir, is)
      END DO
      DO il = 1, nspln
        IF ((SQRT(ggnh(il)) * twopibya) > 1.0e-6_dp) THEN
          DO ir = 1, meshv(is)
            xrg = rr(ir, is) * SQRT(ggnh(il)) * twopibya
            IF (xrg > 1.0e-12_dp) THEN
              dfint(ir) = fint(ir) * SIN(xrg) / xrg * rw(ir, is)
            ELSE
              dfint(ir) = fint(ir) * rw(ir, is)
            END IF
          END DO
        ELSE
          DO ir = 1, meshv(is)
            dfint(ir) = fint(ir) * rw(ir, is)
          END DO
        END IF
        CALL simpsn(meshv(is), dfint(1), flx)
        voo(il) = fourpi * flx
      END DO
      CALL spline_inter_d(nspln, ggnh, voo, hg(1), vo, dvo, ngrho_l)
      DO ig = 1, ngrho_l
        dform(is, ig) = dvo(ig) / cell_volume
      END DO
    END DO
    DEALLOCATE(voo, vo, dvo, ggnh)
  END SUBROUTINE nlcc_form_deriv

  !==========================================================================
  ! nlcc_density_update
  !--------------------------------------------------------------------------
  ! Purpose: core density of the cell on the real-space grid.
  ! Equation (section 2): rho_c(G) = sum_s rho_c,s(G) * sum_{I in s} eigr(G,I),
  !   then rho_c(r) is the inverse FFT. eigr is the structure factor just
  !   built by exp_igrxfactor. Atom order is species-major, matching eigr.
  ! Arguments: none. Reads rhoc_form, eigr, atom_p_sp. Writes rho_c_r.
  ! Parallelisation: the FFT is the existing density transform (rhog2r).
  ! Spec section: NLCC_PLAN.md section 2 and dorb. Test N-b.
  !==========================================================================
  SUBROUTINE nlcc_density_update()
    USE cell_types, ONLY: g0_stat, hg, ngrho_l, nnr1
    USE fft_maps, ONLY: map_grid1d_m, map_grid1d_p, max_fft
    USE ions_types, ONLY: atom_p_sp, eigr, sp_t, upf_nlcc_on
    USE fft_interface
    IMPLICIT NONE
    INTEGER :: is, ia, isa, ig, ir, ig0
    COMPLEX(KIND=dp), ALLOCATABLE :: rhoc_g(:)
    COMPLEX(KIND=dp), POINTER :: work(:)

    IF (.NOT. ALLOCATED(rhoc_form)) THEN
      WRITE(*,*) 'NLCC: form factor missing before the density update'
      STOP
    END IF

    ALLOCATE(rhoc_g(ngrho_l), work(max_fft))
    rhoc_g = (0.0_dp, 0.0_dp)
    isa = 0
    DO is = 1, sp_t
      DO ia = 1, atom_p_sp(is)
        isa = isa + 1
        IF (.NOT. upf_nlcc_on(is)) CYCLE
        DO ig = 1, ngrho_l
          rhoc_g(ig) = rhoc_g(ig) + rhoc_form(is, ig) * eigr(ig, isa)
        END DO
      END DO
    END DO

    work = (0.0_dp, 0.0_dp)
    DO ig = 1, ngrho_l
      work(map_grid1d_m(ig)) = CONJG(rhoc_g(ig))
      work(map_grid1d_p(ig)) = rhoc_g(ig)
    END DO
    ig0 = 0
    IF (g0_stat) THEN
      DO ig = 1, ngrho_l
        IF (hg(ig) < 1.0e-5_dp) ig0 = ig
      END DO
    END IF
    ! Same G=0 slot rule as rhog2r: do not store conj(G=0) on top of G=0.
    IF (ig0 > 0) work(map_grid1d_p(ig0)) = rhoc_g(ig0)
    CALL fft_backward(work)

    IF (ALLOCATED(rho_c_r)) THEN
      IF (SIZE(rho_c_r, 1) /= INT(nnr1)) DEALLOCATE(rho_c_r)
    END IF
    IF (.NOT. ALLOCATED(rho_c_r)) ALLOCATE(rho_c_r(nnr1))
    DO ir = 1, nnr1
      rho_c_r(ir) = REAL(work(ir), dp)
    END DO

    DEALLOCATE(rhoc_g, work)
  END SUBROUTINE nlcc_density_update

  !==========================================================================
  ! nlcc_forces
  !--------------------------------------------------------------------------
  ! Purpose: add the core-correction force onto the ionic force array.
  ! Equation (section 2), full sphere, G the physical wavevector (bohr**-1):
  !   F_I = - integral V_xc(r) * d rho_c(r) / d R_I  dr
  !       = Omega * sum_G conj(V_xc(G)) * (i G) * rho_c,s(G) * exp(-i G.R_I)
  !   Open shell: V_xc = (V_xc,1 + V_xc,2) / 2.
  !   The density list stores one hemisphere. For a real V_xc and a real
  !   form factor, the -G term is the conjugate of the +G term, and G = 0
  !   has no derivative, so the sum is
  !     2 * Omega * twopibya * Re[ eigr * rho_c,s(G) * conj(V_xc(G)) * (i g) ]
  !   over the stored G vectors except G = 0. g is gvec, in 2*pi/a units,
  !   and i*G = twopibya * (i g). The prefactor is the same OMTP as
  !   local_pp_forces. V_xc(G) is the forward FFT of the stored real-space
  !   potential (fft_forward scales by 1/N, the same convention as rho_g).
  ! Arguments: none. Reads vxc_r, rhoc_form, eigr, gvec. Adds to force.
  ! Parallelisation: each rank adds the G vectors it owns. No reduction
  !   here. local_pp_forces does not reduce either; geom_opt, the Davidson
  !   geometry path and bomd sum force afterwards with MPI_GlobSumR2.
  ! Spec section: NLCC_PLAN.md section 2 and C4. Tests N-g, N-i.
  !==========================================================================
  SUBROUTINE nlcc_forces()
    USE cell_types, ONLY: cell_volume, g0_stat, gvec, ngrho_l, nnr1, twopibya
    USE electronic_state, ONLY: nspin_den
    USE fft_maps, ONLY: map_grid1d_p, max_fft
    USE ions_types, ONLY: atom_p_sp, eigr, force, sp_t, upf_nlcc_on
    USE fft_interface, ONLY: fft_forward
    IMPLICIT NONE
    INTEGER :: is, ia, isa, ig, ir, ig1
    REAL(KIND=dp) :: omtp
    COMPLEX(KIND=dp) :: vc, gx, gy, gz, tx, ty, tz
    COMPLEX(KIND=dp), ALLOCATABLE :: vxc_g(:)
    COMPLEX(KIND=dp), POINTER :: work(:)

    IF (.NOT. ALLOCATED(rhoc_form)) THEN
      WRITE(*,*) 'NLCC: form factor missing before the force'
      STOP
    END IF
    IF (.NOT. ALLOCATED(vxc_r)) THEN
      WRITE(*,*) 'NLCC: V_xc is not stored before the force'
      STOP
    END IF
    IF (SIZE(vxc_r, 1) < INT(nnr1) .OR. SIZE(vxc_r, 2) < nspin_den) THEN
      WRITE(*,*) 'NLCC: stored V_xc does not match the grid or nspin_den'
      STOP
    END IF

    ALLOCATE(work(max_fft), vxc_g(ngrho_l))
    work = (0.0_dp, 0.0_dp)
    IF (nspin_den == 1) THEN
      DO ir = 1, nnr1
        work(ir) = CMPLX(vxc_r(ir, 1), 0.0_dp, KIND=dp)
      END DO
    ELSE
      DO ir = 1, nnr1
        work(ir) = CMPLX(0.5_dp * (vxc_r(ir, 1) + vxc_r(ir, 2)), 0.0_dp, KIND=dp)
      END DO
    END IF
    CALL fft_forward(work)
    DO ig = 1, ngrho_l
      vxc_g(ig) = work(map_grid1d_p(ig))
    END DO
    DEALLOCATE(work)

    ! Same hemisphere factor and G=0 skip as local_pp_forces.
    omtp = 2.0_dp * cell_volume * twopibya
    ig1 = 1
    IF (g0_stat) ig1 = 2
    DO ig = ig1, ngrho_l
      gx = CMPLX(0.0_dp, gvec(1, ig), KIND=dp)
      gy = CMPLX(0.0_dp, gvec(2, ig), KIND=dp)
      gz = CMPLX(0.0_dp, gvec(3, ig), KIND=dp)
      vc = CONJG(vxc_g(ig))
      isa = 0
      DO is = 1, sp_t
        IF (upf_nlcc_on(is)) THEN
          tx = rhoc_form(is, ig) * vc * gx
          ty = rhoc_form(is, ig) * vc * gy
          tz = rhoc_form(is, ig) * vc * gz
        END IF
        DO ia = 1, atom_p_sp(is)
          isa = isa + 1
          IF (.NOT. upf_nlcc_on(is)) CYCLE
          force(1, ia, is) = force(1, ia, is) + REAL(eigr(ig, isa) * tx, KIND=dp) * omtp
          force(2, ia, is) = force(2, ia, is) + REAL(eigr(ig, isa) * ty, KIND=dp) * omtp
          force(3, ia, is) = force(3, ia, is) + REAL(eigr(ig, isa) * tz, KIND=dp) * omtp
        END DO
      END DO
    END DO
    DEALLOCATE(vxc_g)
  END SUBROUTINE nlcc_forces

END MODULE nlcc
