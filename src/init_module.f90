MODULE init_module
CONTAINS
SUBROUTINE initialize
  USE kinds
  USE mympi
  USE max_parameter_pp
  USE constants
  ! Phase 4: pull symbols from domain modules (was system_data_types facade).
  USE parallel_env, ONLY: ionode, ncpu, n_cp_grps
  USE run_control, ONLY: coordinate_unit, dav, PATHOFINPUT, read_restart, task_option, write_restart
  USE cell_types, ONLY: a_cell, a_lattice, b_cell, cell_volume, cutoff, gamma_point, Gcutoff, ngrho_l, nlp, &
    NNR1, nrgrids, primitive_vec, symmetry_str, twopibya, twopibya2, use_user_mesh, user_mesh, &
    g0_stat, gvec, ngpw_l
  USE kpoint_types, ONLY: kpoints_present, kpt_active
  USE kpoints, ONLY: kpt_apply_list_cutoff, kpt_build_basis, kpt_check_basis, &
    kpt_report, kpt_restore_cutoff, kpt_setup
  USE fft_maps, ONLY: map_grid1d_m_pw, map_grid1d_p_pw, max_fft
  USE electronic_state, ONLY: orb, func_string, hfx_scale, is_hybrid_func, is_lsd_but_not, open_shell, &
    MULTIPLICITY, n_el_down, n_el_up, nspin_den, NSPIN, nstate, occ, rho, rho_g, tn_velec, use_ace, v_pot
  USE ions_types, ONLY: any_nlcc, atco, atmass, atom_mass, atom_p_sp, eigr, eigr_pw, eigrxrhos, eigrxvps, &
    L_UPF, ppfile, sp_t, SYMBOL, upf_nlcc_on, upf_nlcc_q, z
  USE yamlread
  USE set_cell
  USE gvectors
  USE fft_interface, ONLY: prepare_fft
  USE exp_igr
  USE nlcc, ONLY: nlcc_form_factor
  USE atomic_basis
  USE potential
  USE density
  USE xc
  USE wfn_initialize
  USE pseudopotential
  USE k2_checks, ONLY: k2_run_checks
  USE pseudopotential_k, ONLY: build_twnl_k
  USE wfn_initialize_k, ONLY: k_minimizer_bands, wfn_initialize_orb_k
  USE bands_k, ONLY: bands_guard
  USE scf_davidson_k_mod, ONLY: k_davidson_bands
  USE k3_checks, ONLY: k3_run_checks
  USE total_energy_k, ONLY: k_ewald_shells
  USE total_charge_mod, ONLY: apply_total_charge
  USE restart_write_mod
  USE restart_cell, ONLY: restart_cell_loaded, restart_k_setup, restart_read_cell
  USE restart_k, ONLY: k_restart_ortho, restart_read_geo_k, restart_read_wf_k
  USE timers
  IMPLICIT NONE
  INTEGER ::i,is,ia,nocc,nextra, cell_restart_step
  REAL(KIND=dp), ALLOCATABLE :: occ_tmp(:)
  IF(ionode)WRITE(6,'(A,I10)')'Number of MPI processes = ', ncpu

  ! READ INPUTS
  CALL tm_start(TM_INIT_READ)
  PATHOFINPUT='./'
  if(IONODE)CALL read_and_print
  CALL reading_input
  CALL tm_stop(TM_INIT_READ)
  CALL set_cp_groups   ! NEW — split MPI_COMM_WORLD into CP groups
  IF (task_option == 'BANDS') CALL bands_guard
  CALL atom_info
  !CALL readcoordinate(coordinate_file)
  
  nlp = 0
  ! Overwritten by k_ewald_shells once a_cell and cell_volume are set (5.12, E2).
  ! D7: no KPOINTS block keeps the Gamma path. Gcutoff%pw is not rewritten there.
  gamma_point=.TRUE.
  IF (kpoints_present) gamma_point = .FALSE.
  kpt_active = .NOT. gamma_point
  nspin_den = 1 !dfault
  is_lsd_but_not=.FALSE.

! Cutoffs
  cutoff%rho  = cutoff%pw*4.d0

! Setting Lattice Vectors
! a_cell is consists of three columns; a1_vector, a2_vector, a3_vector as columns

  ALLOCATE(a_cell(3,3))
  CALL set_vec(primitive_vec(1),primitive_vec(2),primitive_vec(3),a_cell,symmetry_str)
! Calculate Cell Volume
  cell_volume=get_cell_volume(a_cell)

! a_1 vector mod is set as this constant
  a_lattice =  primitive_vec(1)!DSQRT(a_cell(1,1)**2+a_cell(2,1)**2+a_cell(3,1)**2)
  twopibya = 2.0_dp*pi/a_lattice
  twopibya2 = twopibya*twopibya

! G-cutoffs
  Gcutoff%pw  = cutoff%pw/twopibya2
  Gcutoff%rho = cutoff%rho/twopibya2

! Calculate Reciprocal Lattice vectors
  ALLOCATE(b_cell(3,3))
  CALL set_b_cell(a_lattice,a_cell,b_cell) !b_cell in 2pi/|a1} units
  IF(IONODE)write(6, "(3A)")repeat(" ",35),"SIMULATION PARAMETERS",repeat(" ", 27)
  IF(IONODE)write(6,"(A)")repeat("*", 93)

  IF(IONODE)WRITE(*,"(A40,F16.6)") "Wavefunction Cutoff (Ry) = ", cutoff%pw
  IF(IONODE)WRITE(*,"(A40,F16.6)") "Density Cutoff (Ry)     = ", cutoff%rho
  IF(IONODE)WRITE(*,"(A40,3A)") "Exchange Correlation functional"
  IF(IONODE)WRITE(*,"(A40,A)")"Exchange : ",func_string(1),"Correlation : ",func_string(2), "Exchange-Correlation : ",func_string(3)
  IF(IONODE)write(6,"(A)")repeat("*", 93)
  IF(IONODE)write(6, "(3A)")repeat(" ",42),"SUPERCELL",repeat(" ", 42)
  IF(IONODE)write(6,"(A)")repeat("*", 93) 
  IF(ionode)THEN
    WRITE(*,"(2A)") "Lattice Type = ",symmetry_str
    WRITE(*,"(A,F16.6)") "Lattice Constant (Bohr) = ", a_lattice
    WRITE(*,"(A,F16.6)") "Cell Volume (Bohr^3)    = ", cell_volume
    write(*,"(A,F16.6)") "Reciprocal Lattice Vector (2pi Bohr^-1)"
    write(*,"(A,3F16.6)") 'B1 =', b_cell(1:3,1)/a_lattice
    write(*,"(A,3F16.6)") 'B2 =', b_cell(1:3,2)/a_lattice
    write(*,"(A,3F16.6)") 'B3 =', b_cell(1:3,3)/a_lattice
  END IF
  IF(IONODE)write(6,"(A)")repeat("*", 93)
  IF(IONODE)write(6, "(3A)")repeat(" ",42),"SPECIES",repeat(" ", 42)
  IF(IONODE)write(6,"(A)")repeat("*", 93)
  IF(IONODE)write(6, "(2A)")repeat(" ",30),coordinate_unit
  IF(IONODE)write(6,"(A5,3A16,A20)")"TYPE","X    ","Y    ","Z    ","PSEUDOPOTENTIAL"
  IF(IONODE)write(6,"(A)")repeat("-", 93)
!  DO IS=1,sp_t
!   DO IA=1,atom_p_sp(IS)
!     IF(IONODE)write(6,"(A5,3F16.7,A33)")symbol(z(IS)),(ATCO(I,IA,IS),I=1,3),PPFILE(IS)
!   ENDDO
!  ENDDO 
!  IF(IONODE)write(6,"(A)")repeat("*", 93)
  
  ! Set real space grids (tuned to FFT)
  ALLOCATE(nrgrids(3))
  CALL set_r_grids(a_cell,cutoff%rho,nrgrids)
  IF (use_user_mesh) THEN
    IF(IONODE) THEN
      WRITE(*,'(A,3I6)') " Default real-space mesh : ", nrgrids
      WRITE(*,'(A,3I6)') " User-defined mesh (used): ", user_mesh
    ENDIF
    IF (ANY(user_mesh < nrgrids) .AND. IONODE) &
      WRITE(*,*) "WARNING: user MESH is smaller than the sampling-theorem mesh; density cutoff may alias."
    IF (ANY(user_mesh < ncpu)) THEN
      IF(IONODE) WRITE(*,*) "ERROR: MESH smaller than number of MPI processes."
      STOP
    ENDIF
    nrgrids = user_mesh
  ENDIF
  IF (IONODE) WRITE(*,'(A,3I6)') ' Real-space mesh : ', nrgrids





  CALL tm_start(TM_INIT_PSEUDO)
  CALL read_pp_file
    DO IS=1,sp_t
   DO IA=1,atom_p_sp(IS)
     atmass(z(is))=atom_mass(z(is))* amu_au
     IF(IONODE)write(6,"(A5,3F16.7,10x,A33)")symbol(z(IS)),(ATCO(I,IA,IS),I=1,3),PPFILE(IS)
   ENDDO
  ENDDO
  DO IS=1,sp_t
    IF (ASSOCIATED(upf_nlcc_on)) THEN
      IF (upf_nlcc_on(IS)) THEN
        IF (IONODE) WRITE(*,'(A,I3,A,ES16.8)') ' core correction: yes species', IS, &
          ' charge = ', upf_nlcc_q(IS)
      ELSE
        IF (IONODE) WRITE(*,'(A,I3)') ' core correction: no species', IS
      END IF
    ELSE
      IF (IONODE) WRITE(*,'(A,I3)') ' core correction: no species', IS
    END IF
  END DO
  IF(IONODE)write(6,"(A)")repeat("*", 93)
  CALL tm_stop(TM_INIT_PSEUDO)


  ! Cell restart: the plane waves belong to the basis cell, not the input cell.
  ! Read it before the G list and the mesh are built.
  IF (read_restart .AND. task_option == 'CELL_OPTIMIZATION') THEN
    CALL restart_read_cell(cell_restart_step)
  END IF

  ! Gamma: Gcutoff%pw is the G-list cutoff, so ngpw is unchanged.
  ! k path: the builder sees Gcut_list, then the physical cutoff is restored.
  CALL tm_start(TM_INIT_GVEC)
  IF (gamma_point) THEN
    CALL set_ngvectors
    CALL set_reciprocal
  ELSE
    IF (restart_cell_loaded()) THEN
      CALL restart_k_setup()
    ELSE
      CALL kpt_setup(b_cell, Gcutoff%pw, Gcutoff%rho)
    END IF
    CALL kpt_apply_list_cutoff(Gcutoff%pw)
    CALL set_ngvectors
    CALL set_reciprocal
    CALL kpt_restore_cutoff(Gcutoff%pw)
  END IF
  CALL tm_stop(TM_INIT_GVEC)

   IF (write_restart .OR. read_restart) CALL restart_gather_mapgp   ! NEW
 
  CALL tm_start(TM_INIT_FFT)
  CALL prepare_fft
  CALL tm_stop(TM_INIT_FFT)

  IF (.NOT. gamma_point) THEN
    CALL kpt_build_basis(ngpw_l, gvec(:, 1:ngpw_l), g0_stat, &
                         map_grid1d_p_pw, map_grid1d_m_pw)
    CALL kpt_check_basis(ngpw_l, gvec(:, 1:ngpw_l), g0_stat, &
                         map_grid1d_p_pw, map_grid1d_m_pw, max_fft)
    CALL kpt_report()
  END IF
  ! K4G (5.12, D8 = b): one nlp for both paths.
  CALL k_ewald_shells

  CALL tm_start(TM_INIT_FORMFAC)
  if(l_upf)then
    CALL form_factor_upf
  else
     CALL form_factor
  endif
  IF (any_nlcc) CALL nlcc_form_factor
  CALL exp_igrxfactor !!    STRUCTURE FACTOR CALCULATION
  CALL setbasis
  CALL apply_total_charge
  CALL tm_stop(TM_INIT_FORMFAC)
  IF(IONODE)WRITE(*,"(A40,I5)") "Total Number of Valence Electrons = ", tn_velec
  IF(IONODE)WRITE(*,"(A40,I5)") "Total Number of Valence Orbital = ",nstate
  !IF(IONODE)WRITE(*,"(A40,13F5.1)") "occ = ", (occupation(I),I=1,nstate)
  IF(IONODE)WRITE(*,"(A40)") "occ = "
  IF(IONODE)WRITE(*,"(13F5.1)")(occ(I),I=1,nstate)

  ! Phase 5: empty bands for Davidson only (Spec §5.9 / §6.5). Minimizer path unchanged.
  ! Skip the resize when scf_davidson will STOP (hybrid, extra CP groups, open
  ! shell). Open-shell multiplicity below uses nstate as the occupied count.
  IF (dav%solver == 'davidson' .AND. .NOT. open_shell .AND. gamma_point .AND. &
      n_cp_grps == 1 .AND. .NOT. is_hybrid_func .AND. hfx_scale <= 0.0_dp .AND. &
      .NOT. use_ace) THEN
    nocc = nstate
    dav%nocc = nocc
    IF (dav%nbnd_extra < 0) THEN
      nextra = MAX(4, (nocc + 9) / 10)   ! max(4, ceil(0.1*nocc))
    ELSE
      nextra = dav%nbnd_extra
    END IF
    dav%nbnd_extra = nextra
    IF (nextra > 0) THEN
      ALLOCATE(occ_tmp(nocc))
      occ_tmp = occ(1:nocc)
      DEALLOCATE(occ)
      ALLOCATE(occ(nocc + nextra))
      occ(1:nocc) = occ_tmp
      occ(nocc + 1:nocc + nextra) = 0.0_dp
      DEALLOCATE(occ_tmp)
      nstate = nocc + nextra
      IF (IONODE) THEN
        WRITE(*,"(A40,I5)") "Davidson empty bands (nbnd_extra) = ", nextra
        WRITE(*,"(A40,I5)") "Davidson nstate (occ+empty) = ", nstate
      END IF
    END IF
  END IF
  ! K3: the same band extension on the k path. The Gamma path does not reach it.
  ! TASK: BANDS keeps nstate at the occupied count. NBND is separate.
  IF (.NOT. gamma_point .AND. task_option /= 'BANDS') CALL k_davidson_bands

  IF(open_shell)THEN
    NSPIN = (MULTIPLICITY-1) ! no of unpaired electron
    n_el_up   = INT((NSTATE-NSPIN)/2.0d0) ! no of alpha electron
    n_el_down = INT((NSTATE+NSPIN)/2.0d0) ! no of alpha electron
    IF(ionode)WRITE(*,*)"No. of alpha electrons =", n_el_up
    IF(ionode)WRITE(*,*)"No. of beta electrons =", n_el_down
    IF(NSTATE.NE.n_el_up+n_el_down.OR.n_el_up.LT.0.OR.n_el_down.LT.0)THEN
        WRITE(*,*)"Incorrect multiplicity"
        STOP
    ENDIF
  ENDIF

  call distribute_orb
  ! IF(IONODE.OR..TRUE.) WRITE(*,'(A,I4,A,I4,A,I4,A,I4)') &
  !"ORB DEBUG icpu=",icpu," state_range(1)=",state_range(icpu,1), &
  !" state_range(2)=",state_range(icpu,2)," nstate_local=",nstate_local
  call distribute_atom

  CALL tm_start(TM_INIT_POTENTIAL)
  CALL eval_pot

  CALL rhog2r
  CALL cal_vpot_ex
  CALL tm_stop(TM_INIT_POTENTIAL)
  CALL tm_start(TM_INIT_PROJ)
  if(l_upf) then
      DO i=1,sp_t
      CALL upf_nlppgrid(i)
      ENDDO
      CALL upf_nlpro
  else
      DO i=1,sp_t
      CALL nlppgrid(i)
      ENDDO
      CALL nlpro
  endif

  ! K3: projector form factors at k+G, the k counterpart of nlpro above.
  IF (.NOT. gamma_point) CALL build_twnl_k
  CALL tm_stop(TM_INIT_PROJ)

  ! K2 checks. Returns immediately unless AMDKIIT_K2_CHECKS is set.
  ! The Gamma path does not reach this call.
  IF (.NOT. gamma_point) CALL k2_run_checks

  CALL tm_start(TM_INIT_WFN)
  ! TASK: BANDS builds its own guess, one k point at a time (bands_run).
  IF (gamma_point) THEN
    CALL wfn_initialize_orb
  ELSE IF (task_option /= 'BANDS') THEN
    CALL wfn_initialize_orb_k
  END IF
  ! K3-0 checks. Returns immediately unless AMDKIIT_K3_CHECKS is set.
  ! Gamma runs only the ewald tag (K4G).
  CALL k3_run_checks
  ! 5.14: empty bands on the k minimizer, after the guess so K3-0 still sees
  ! the occupied columns. The Gamma path does not reach this call.
  IF (.NOT. gamma_point .AND. task_option /= 'BANDS') CALL k_minimizer_bands
  CALL tm_stop(TM_INIT_WFN)

  CALL tm_start(TM_INIT_RESTART)
    IF (read_restart) THEN
    IF (TASK_OPTION.EQ.'GEOMETRY_OPTIMIZATION') THEN
      IF (gamma_point) THEN
        CALL restart_read_geoopt_state
      ELSE
        CALL restart_read_geo_k
      END IF
      DEALLOCATE(eigr,eigrxrhos,eigrxvps,eigr_pw)   ! only needed because ATCO just changed
      CALL exp_igrxfactor
      IF (gamma_point) THEN
        CALL ortho_gs(orb)
      ELSE
        CALL k_restart_ortho
      END IF
    ELSE IF (TASK_OPTION == 'CELL_OPTIMIZATION') THEN
      ! Coefficients belong to the basis cell. cell_optimize then moves to the
      ! present cell stored in the restart file.
      IF (gamma_point) THEN
        CALL restart_read_geoopt_state
      ELSE
        CALL restart_read_geo_k
      END IF
      DEALLOCATE(eigr, eigrxrhos, eigrxvps, eigr_pw)
      CALL exp_igrxfactor
      IF (gamma_point) THEN
        CALL ortho_gs(orb)
      ELSE
        CALL k_restart_ortho
      END IF
    ELSE
      IF (gamma_point) THEN
        CALL restart_read_wfopt_coeff               ! ATCO never changes here — untouched, as validated
      ELSE
        CALL restart_read_wf_k
      END IF
    ENDIF
  ENDIF

  CALL tm_stop(TM_INIT_RESTART)

    IF(open_shell)THEN
    is_lsd_but_not=.FALSE.
    nspin_den = 2
    DEALLOCATE(RHO,Rho_G,V_POT)
    ALLOCATE(RHO(NNR1,nspin_den),Rho_G(NGRHO_l,nspin_den),V_POT(NNR1,nspin_den))
    ENDIF
END SUBROUTINE initialize
END MODULE init_module
