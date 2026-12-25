MODULE do_opt
  USE timers   ! timing report (tm_start/tm_stop/tm_lap); no effect on results
contains

! Phase 5: branch to Davidson SCF without editing the wfn_opt body.
subroutine electronic_step(geo_step)
  USE run_control, ONLY: dav
  USE scf_davidson_mod, ONLY: scf_davidson
  USE cell_types, ONLY: gamma_point
  USE scf_davidson_k_mod, ONLY: scf_davidson_k
  USE wfn_opt_k_mod, ONLY: wfn_opt_k
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: geo_step
  IF (dav%solver == 'davidson') THEN
    IF (gamma_point) THEN
      CALL scf_davidson(geo_step)
    ELSE
      CALL scf_davidson_k(geo_step)
    END IF
  ELSE
    IF (gamma_point) THEN
      CALL wfn_opt(geo_step)
    ELSE
      CALL wfn_opt_k(geo_step)
    END IF
  END IF
end subroutine electronic_step

subroutine optimize
  USE kinds
  USE mympi
  USE max_parameter_pp
  USE constants
  USE parallel_env, ONLY: IONODE
  USE run_control, ONLY: TASK_OPTION, wf_opt, geo_opt, dav, write_restart
  USE cell_types, ONLY: gamma_point
  USE restart_k, ONLY: restart_write_wf_k
  USE restart_write_mod, ONLY: restart_write_wfopt_coeff
  USE electronic_state, ONLY: use_ace, status_ace
  !USE ace_module, ONLY: use_ace, status_ace
  implicit NONE
  IF(IONODE)write(6, "(3A)")repeat(" ",35),"OPTIMIZATION DETAILS",repeat(" ",27)
  IF(IONODE)write(6,"(A)")repeat("*", 93)

  if(TASK_OPTION.eq.'WAVEFUNCTION_OPTIMIZATION')then
    IF(IONODE)WRITE(*,"(A25)") "Wavefunction Optimization"
    IF(IONODE)write(6,"(A)")repeat("-", 93)
    IF(IONODE)WRITE(*,"(A22,A20)") "Minimizer : ",wf_opt%minimizer
    IF(IONODE)WRITE(*,"(A22,I18)") "Max Steps : ",wf_opt%max_step
    IF(IONODE)WRITE(*,"(A22,E18.6)") "Gradient Cutoff : ",wf_opt%g_cutoff
    IF(IONODE)WRITE(*,"(A22,E18.6)") "Energy Cutoff : ",wf_opt%e_cutoff
    IF(IONODE)WRITE(*,"(A22,A20)") "Electronic solver : ", TRIM(dav%solver)
    IF(IONODE)WRITE(*,"(3A)")repeat(" ",28),"Wavefunction Optimization Starts",repeat(" ",28)
    IF(IONODE)write(6,"(A)")repeat("*", 93)
    IF(IONODE)WRITE(*,'(A5,A19,A25,A25,A18)')"ITER","KS ENERGY","ENERGY CHANGE","MAX. GRADIENT","CPU TIME (ms)"
    IF(IONODE)write(6,"(A)")repeat("*", 93)

    ! ACE has no MTS levels here -- in scope for the whole run.
    if(use_ace) status_ace = .true.

  CALL electronic_step(0)
  ! The conjugate-gradient minimizers write their own restart.
  IF (write_restart .AND. dav%solver == 'davidson') THEN
    IF (gamma_point) THEN
      CALL restart_write_wfopt_coeff
    ELSE
      CALL restart_write_wf_k
    END IF
  END IF

  else
    IF(IONODE)WRITE(*,"(A25)") "Wavefunction Optimization"
    IF(IONODE)write(6,"(A)")repeat("-", 93)
    IF(IONODE)WRITE(*,"(A20,A20)") "Minimizer : ",wf_opt%minimizer
    IF(IONODE)WRITE(*,"(A20,I18)") "Max Steps : ",wf_opt%max_step
    IF(IONODE)WRITE(*,"(A20,E18.6)") "Gradient Cutoff : ",wf_opt%g_cutoff
    IF(IONODE)WRITE(*,"(A20,E18.6)") "Energy Cutoff : ",wf_opt%e_cutoff

    IF(IONODE)write(6,"(A)")repeat(".", 93)
    IF(IONODE)WRITE(*,"(A23)") "Geometry Optimization"
    IF(IONODE)write(6,"(A)")repeat("-", 93)
    IF(IONODE)WRITE(*,"(A20,A20)") "Minimizer : ", geo_opt%minimizer
    IF(IONODE)WRITE(*,"(A20,I18)") "Max Steps : ",geo_opt%max_step
    IF(IONODE)WRITE(*,"(A20,E18.6)") "Gradient Cutoff : ",geo_opt%g_cutoff
    IF(IONODE)write(6,"(A)")repeat("-", 93)
    IF(IONODE)WRITE(*,"(3A)")repeat(" ",32),"Geomtry Optimization Starts",repeat(" ",32)
    IF(IONODE)write(6,"(A)")repeat("*", 93)
    IF(IONODE)WRITE(*,'(A5,A19,A25,A25,A18)')"ITER","KS ENERGY","ENERGY CHANGE","MAX. GRADIENT","CPU TIME (ms)"
    IF(IONODE)write(6,"(A)")repeat("*", 93)

    ! ACE has no MTS levels here either -- in scope for the whole run.
    if(use_ace) status_ace = .true.

    IF(geo_opt%minimizer=="LBFGS")CALL geom_opt_lbfgs
  endif
end subroutine optimize

subroutine wfn_opt(geo_step)
  USE kinds
  USE mympi
  USE max_parameter_pp
  USE constants
  USE parallel_env, ONLY: debug, icpu, IONODE, n_cp_grps, cp_inter_grp, global_icpu, cp_grp_id, &
       cp_me, ncpu
  USE run_control, ONLY: wf_opt, gopt, tfor, TASK_OPTION, write_restart, restart_freq, &
       CONVWF, print_density, davidson_fixed_pot_test
  USE cell_types, ONLY: ngpw_l, mapgp, ngpw
  USE electronic_state, ONLY: dorb, NSTATE, orb, occ, use_ace, status_ace, switch_ace, gmax, &
       etotal, dir_prev, open_shell, ace_refresh_every
  USE ions_types, ONLY: l_upf
  USE bessel_func
  USE atomic_basis
  USE density
  USE exp_igr
  USE potential
  USE xc
  USE wfn_initialize
  USE gvectors
  USE fft_interface, ONLY: prepare_fft
  USE pseudopotential
  USE total_energy
  USE gradient
  USE nuclear_grad
  USE cg
  USE bfgs_mod
  USE FUNCTION_VAL
  USE backtracking
  USE restart_write_mod
  USE apply_h_mod, ONLY: apply_H, scale_hpsi_to_grad
  USE davidson_validate, ONLY: davidson_fixed_pot_validate
  USE scf_status, ONLY: scf_report

  implicit NONE
  INTEGER :: i
  REAL(KIND=DP)::etotal_prev,w_start,w_end,detot
  integer,intent(in)::geo_step
  ! ace_conv_phase: 0 = normal, 1 = next step rebuilds after convergence,
  ! 2 = converging again on that fresh projector. Unused when ACE_REFRESH = 0.
  INTEGER :: ace_conv_phase
  INTEGER :: ace_pcg_step
  LOGICAL :: ace_postconv_rebuild
  LOGICAL :: ace_rebuild_step
  CALL tm_start(TM_WFN_OPT)   ! timing
  etotal_prev=0.0d0
  ace_conv_phase = 0
  ace_pcg_step = 0
  ace_postconv_rebuild = .FALSE.
  
   IF (debug)wRITE(*,*) "DEBUG: rank icpu=",icpu," ngpw_l=",ngpw_l, &
             " mapgp(1:ngpw_l) min=",MINVAL(mapgp(1:ngpw_l)), &
             " max=",MAXVAL(mapgp(1:ngpw_l))
  IF (debug .AND. IONODE) WRITE(*,*) "DEBUG: global NGPW=",ngpw


  DO I=1,wf_opt%max_step
  ace_postconv_rebuild = .FALSE.
  ace_rebuild_step = .FALSE.
  CALL cpu_time(w_start)
  CALL eval_density
  call rhor2g
  CALL eval_pot
  CALL cal_vpot_ex
  gopt=.FALSE.
  CALL pp_energy
  !CALL e_total
  !------------------------------------------------------------------
  ! Phase 1 (Spec §6.1): pure fixed-potential apply_H, then scale to
  ! the legacy electronic gradient dorb = -f * H|psi>. FORCES (Lagrange
  ! projection) stays on the minimizer path only. HFX/ACE, when active,
  ! still adds into dorb inside e_total after this block (unchanged).
  !------------------------------------------------------------------
  dorb(1:NGPW_L:1,1:NSTATE)=(0._dp,0._dp)
  CALL apply_H(NSTATE, orb, dorb)
  CALL scale_hpsi_to_grad(NSTATE, occ, dorb)

  !--------------------------------------------------------------
  ! ACE: iteration 1 of this SCF loop always rebuilds the projector
  ! from a full exact-exchange calculation; every later iteration
  ! reuses it. Only matters when ACE is actually in scope.
  !--------------------------------------------------------------
  IF (use_ace .AND. status_ace) THEN
     switch_ace = .TRUE.
     IF (I == 1) switch_ace = .FALSE.
     ace_postconv_rebuild = .FALSE.
     IF (ace_refresh_every > 0) THEN
        IF (MOD(I - 1, ace_refresh_every) == 0) switch_ace = .FALSE.
        IF (ace_conv_phase == 1) THEN
           switch_ace = .FALSE.
           ace_postconv_rebuild = .TRUE.
           ace_conv_phase = 2
           ace_rebuild_step = .TRUE.
        END IF
     END IF
  ENDIF

  CALL e_total
  CALL FORCES
  CALL CHK_TFOR(I,gmax)
  ! CHK_TFOR asks for forces only close to convergence. The last step always
  ! computes them, or an SCF that ends at MAX_STEPS would leave them at zero
  ! (or, in MD, at those of the previous step).
  IF (I == wf_opt%max_step .AND. (TASK_OPTION == 'GEOMETRY_OPTIMIZATION' .OR. &
       TASK_OPTION == 'MOLECULAR_DYNAMICS')) tfor = .TRUE.
  if(tfor) then
  CALL E_SR
  CALL local_pp_forces!(force)
   if(l_upf)then
     CALL upf_NLFOR
   else
     CALL NLFOR
   endif
  endif
  !DEALLOCATE(V_POT) !TODO
  ! The post-convergence rebuild changes the gradient discontinuously.
  ! PCG scales the old search direction by g_new/g_old, which overflows
  ! when the previous gradient was already at the cutoff, so that rebuild
  ! restarts PCG at step 1. Periodic rebuilds keep the existing direction.
  ! ace_refresh_every = 0 never sets ace_rebuild_step, so PCG(I) is unchanged.
  IF (ace_rebuild_step) THEN
     ace_pcg_step = 1
  ELSE IF (ace_pcg_step > 0) THEN
     ace_pcg_step = ace_pcg_step + 1
  END IF
  IF (ace_pcg_step > 0) THEN
     CALL PCG(ace_pcg_step)
  ELSE
     CALL PCG(I)
  ENDIF

  !!!CALL eval_GMAX(dorb)!gradient calculation and convergence chk
  !!!call update_wf
  CALL ortho_gs(orb)

    ! ---- DIAG D1: cross-group orb divergence ----
  IF (debug .AND. n_cp_grps > 1 .AND. I <= 5) THEN
    BLOCK
      COMPLEX(KIND=dp), ALLOCATABLE :: c0_chk(:,:)
      REAL(KIND=dp) :: dmax
      ALLOCATE(c0_chk(ngpw_l,nstate))
      c0_chk = orb(1:ngpw_l,1:nstate)
      CALL MPI_GlobSumC2(c0_chk, ngpw_l*nstate, cp_inter_grp)
      c0_chk = c0_chk/DBLE(n_cp_grps)
      dmax = MAXVAL(ABS(orb(1:ngpw_l,1:nstate) - c0_chk))
      WRITE(6,'(A,I3,A,I2,A,I2,A,I3,A,ES12.4)') 'D1 world=',global_icpu-1, &
           ' grp=',cp_grp_id,' me=',cp_me,' iter=',I,' max|C0-<C0>grp|=',dmax
      DEALLOCATE(c0_chk)
    END BLOCK
  ENDIF


  !//===========================================================
  !//  RESTART: STORE trigger check (print-only stub for now)
  !//===========================================================
  IF (TASK_OPTION.EQ.'WAVEFUNCTION_OPTIMIZATION') THEN
    IF (write_restart .AND. restart_freq>0) THEN
      IF (MOD(I,restart_freq)==0) THEN
        IF (IONODE .AND. debug) WRITE(*,*) "DEBUG: RESTART TRIGGER (STORE) at SCF step I=", I
        CALL restart_write_wfopt_coeff
      ENDIF
    ENDIF
  ENDIF
  !//===========================================================





  !DEALLOCATE(V_POT,beta_g,beta_psi)
  CALL cpu_time(w_end)
  CALL tm_lap(TM_WFN_OPT, I)   ! timing trace (level 3)

  !//===========================================================
  !//  RESTART: walltime trigger — MPI-synchronized so every
  !//  rank exits the loop on the SAME iteration (unsynchronized
  !//  per-rank checks would desync ranks and hang the next
  !//  collective call).
  !//===========================================================
  !//  An MD step is always finished: molecular_dynamics checks between steps.
  IF (TASK_OPTION /= 'MOLECULAR_DYNAMICS') THEN
    IF (maxruntime_reached(I)) GOTO 101
  ENDIF
  !//===========================================================

  IF(IONODE) write(6,'(A,I4,3X,F16.6,6X,F16.6,12X,E16.6,8X,F10.1)')"#",i,etotal,abs(etotal_prev-etotal),gmax,(w_end-w_start)*1000
    IF(IONODE.AND.TASK_OPTION .eq.'WAVEFUNCTION_OPTIMIZATION')THEN
  OPEN(7,FILE="SP_ENERGY.dat",STATUS="unknown",position="APPEND")
    write(7,'(I4,3X,F16.6,8X,F10.1)')i,etotal,(w_end-w_start)*1000
  CLOSE(7)
  ENDIF
  etotal_prev=etotal
  IF(CONVWF) THEN
          ! ACE_REFRESH > 0: rebuild once from the converged orbitals, then
          ! keep iterating until that fresh projector is converged.
          ! The rebuild step evaluates full HFX, so it is not the exit step.
          ! ACE_REFRESH = 0 never enters the first branch.
          IF (use_ace .AND. status_ace .AND. ace_refresh_every > 0 .AND. ace_conv_phase == 0) THEN
             ace_conv_phase = 1
             CONVWF = .FALSE.
          ELSE IF (ace_postconv_rebuild) THEN
             CONVWF = .FALSE.
          ELSE
             GOTO 101
          ENDIF
  ENDIF
  ENDDO
  DEALlOCATE(dir_prev)
  101 CONTINUE
  IF (.NOT. maxruntime_stop) CALL scf_report(CONVWF, MIN(I, wf_opt%max_step))
    !//===========================================================
  !//  RESTART: write final state on normal completion of the
  !//  SCF loop -- covers both exit paths (converged early via
  !//  GOTO 101, or exhausted MAX_STEPS), so the true final
  !//  wavefunction is always saved, not just whichever multiple
  !//  of STORE happened to fall before convergence.
  !//===========================================================
  IF (TASK_OPTION.EQ.'WAVEFUNCTION_OPTIMIZATION') THEN
    IF (write_restart) THEN
      IF (IONODE .AND. debug) WRITE(*,*) "DEBUG: RESTART TRIGGER (FINAL) at SCF step I=", MIN(I,wf_opt%max_step)
      CALL restart_write_wfopt_coeff
    ENDIF
  ENDIF
  !//===========================================================

  ! Phase 4: fixed-potential Davidson validation (flag default false).
  IF (TASK_OPTION.EQ.'WAVEFUNCTION_OPTIMIZATION' .AND. davidson_fixed_pot_test) THEN
    CALL davidson_fixed_pot_validate()
  ENDIF

  if(ncpu==1.and.open_shell.and.print_density) then
    call cubefile
  else if(ionode.and.open_shell.and.print_density) then
    write(6,*)"Run serial for rho_spin.cube !! "
  endif
  CALL tm_stop(TM_WFN_OPT)   ! timing
  return
end subroutine wfN_opt
subroutine geom_opt
  USE kinds
  USE mympi
  USE max_parameter_pp
  USE constants
  USE parallel_env, ONLY: IONODE
  USE run_control, ONLY: CONVGEO, geo_opt, GNMAX
  USE cell_types, ONLY: gamma_point
  USE electronic_state, ONLY: etotal, orb
  USE restart_k, ONLY: k_restart_ortho
  USE ions_types, ONLY: atom_t, force, NA_MAX, sp_t, ATCO
  USE exp_igr
  USE potential
  USE xc
  USE wfn_initialize
  USE nuclear_grad
  USE bfgs_mod
  USE FUNCTION_VAL
  USE backtracking
  IMPLICIT NONE
  INTEGER iopt,i
  REAL(KIND=dp), SAVE,POINTER :: x0(:)
  REAL(KIND=dp), SAVE,POINTER :: g0(:)
  REAL(KIND=dp), SAVE,POINTER :: HESS_IN(:,:)
  REAL(KIND=dp) ::gnorm, energyold,g_start,g_end
  SAVE energyold
  ALLOCATE(x0(3*atom_t),g0(3*atom_t),HESS_IN(3*atom_t,3*atom_t))
  CONVGEO=.FALSE.
  energyold=0.0d0
  iopt =0
  opt_loop: DO
  IF(iopt>geo_opt%max_step)EXIT opt_loop
        CALL cpu_time(g_start)
        CALL electronic_step(iopt)
        !energyold=etotal
        CALL MPI_GlobSumR2(force,3*NA_MAX*sp_t)
        CALL convert3dto1d(ATCO,3,NA_max,sp_t,x0,3*atom_t)
        CALL convert3dto1d(-force,3,NA_max,sp_t,g0,3*atom_t)
        write(90,*)x0
        write(91,*)g0
        CALL PRINT_COORDINATE(ATCO,-force,NA_max,sp_t,atom_t,etotal,iopt)
        CALL tm_start(TM_GEO_UPDATE)   ! timing
        CALL GEOOPT_bfgs(iopt,x0,g0,HESS_IN,3*atom_t,energyold,CONVGEO)
        CALL cpu_time(g_end)
        IF(IONODE)write(6,"(A)")repeat("*", 93)
        IF(IONODE)write(6,*)"GEOMETRY UPDATE:"!,etotal,energyold
        IF(IONODE)write(6,'(I5,3X,F16.6,6X,F16.6,12X,E16.6,8X,F10.1)')iopt,etotal,abs(energyold-etotal),GNMAX,(g_end-g_start)*1000
        IF(IONODE)write(6,"(A)")repeat("*", 93)
        IF(CONVGEO) THEN
          CALL tm_stop(TM_GEO_UPDATE)   ! timing
          EXIT opt_loop
        END IF
        CALL convert1dto3d(x0,3*atom_t,ATCO,3,NA_max,sp_t)
        !CALL PRINT_COORDINATE(ATCO,NA_max,sp_t,atom_t,etotal,iopt)
        CALL exp_igrxfactor
        IF (gamma_point) THEN
          CALL ortho_gs(orb)
        ELSE
          CALL k_restart_ortho
        END IF
      iopt=iopt+1
      !IF(IONODE)write(6,"(A)")repeat("*", 93)
      !IF(IONODE)write(6,*)"GEOMETRY UPDATE:"!,etotal,energyold
      !  CALL cpu_time(g_end)
     ! IF(iopt==1)energyold=etotal
      !IF(IONODE)write(6,'(I5,3X,F16.6,6X,F16.6,12X,E16.6,8X,F10.1)')iopt,etotal,abs(energyold-etotal),GNMAX,(g_end-g_start)*1000
      !IF(IONODE)write(6,"(A)")repeat("*", 93)
      CALL tm_stop(TM_GEO_UPDATE)   ! timing
      energyold=etotal
   END DO opt_loop
   deallocate(hess_in)
end subroutine geom_opt
subroutine geom_opt_lbfgs
  USE kinds
  USE mympi
  USE max_parameter_pp
  USE constants
  USE parallel_env, ONLY: IONODE, debug
  USE run_control, ONLY: TASK_OPTION, write_restart, restart_freq, geo_opt, scf_converged
  USE cell_types, ONLY: gamma_point
  USE electronic_state, ONLY: etotal, orb
  USE ions_types, ONLY: atom_t, force, NA_MAX, sp_t, ATCO, eigr, eigrxrhos, eigrxvps, eigr_pw
  USE restart_k, ONLY: k_restart_ortho, restart_write_geo_k
  USE exp_igr
  USE potential
  USE xc
  USE wfn_initialize
  USE nuclear_grad
  USE backtracking
  USE restart_write_mod          ! NEW


  IMPLICIT NONE
  REAL(KIND=dp), SAVE,POINTER :: x0(:)
  REAL(KIND=dp), SAVE,POINTER :: g0(:)
  REAL(KIND=dp), SAVE,POINTER :: DIAG(:)
  REAL(KIND=dp), SAVE,POINTER :: W(:)
  INTEGER NWORK,MSAVE
  REAL(KIND=dp):: XTOL,GTOL,T1,T2,STPMIN,STPMAX
  INTEGER IPRINT(2),IFLAG,IOPT,N,M,MP,LP,J
  INTEGER :: istep_sync(1)
  LOGICAL DIAGCO,i_opt,first_pass

  REAL(KIND=dp) ::gnorm, energyold,g_start,g_end
  REAL(KIND=dp), EXTERNAL :: DDOT
  SAVE energyold
  EXTERNAL LB2
  COMMON /LB3/MP,LP,GTOL,STPMIN,STPMAX
      i_opt=.TRUE.
      first_pass=.TRUE.
      MSAVE=7
      M=5
      IPRINT(1)= 1
      IPRINT(2)= 1
      DIAGCO= .FALSE.
      XTOL= 1.0D-16

      IOPT=0
      IFLAG=0

  ALLOCATE(x0(3*atom_t),g0(3*atom_t),DIAG(3*atom_t))
  NWORK=(3*atom_t)*(2*MSAVE +1)+2*MSAVE
  ALLOCATE(W(NWORK))
  !CONVGEO=.FALSE.
  energyold=0.0d0

  20  CONTINUE
        CALL cpu_time(g_start)
        CALL electronic_step(iopt)
        IF (maxruntime_stop) GO TO 50   ! SCF not finished, no forces
        CALL MPI_GlobSumR2(force,3*NA_MAX*sp_t)
        CALL convert3dto1d(ATCO,3,NA_max,sp_t,x0,3*atom_t)
        force=-force
        CALL convert3dto1d(force,3,NA_max,sp_t,g0,3*atom_t)
        if(i_opt) then 
               CALL PRINT_COORDINATE(ATCO,force,NA_max,sp_t,atom_t,etotal,iopt)
                
               !//===========================================================
               !//  RESTART: geometry-step STORE trigger (coordinate+coeff)
               !//===========================================================
               IF (TASK_OPTION.EQ.'GEOMETRY_OPTIMIZATION') THEN
                 IF (write_restart .AND. restart_freq>0) THEN
                   IF (MOD(iopt,restart_freq)==0) THEN
                     IF (IONODE .AND. debug) WRITE(*,*) "DEBUG: RESTART TRIGGER (GEO STORE) at geometry step iopt=", iopt
                     IF (gamma_point) THEN
                       CALL restart_write_geoopt_state
                     ELSE
                       CALL restart_write_geo_k
                     END IF
                   ENDIF
                 ENDIF
               ENDIF
               !//===========================================================
                    
               iopt=iopt+1
               IF(IONODE)Write(6,"(3A)")repeat("*", 38)," GEOMETRY UPDATE ",repeat("*",38)
        endif
        ! LBFGS sets i_opt inside LB1, and LB1 runs only on ionode, so only
        ! ionode advances iopt. Broadcast that counter or a MAX_STEPS exit
        ! leaves the other ranks in the next electronic step.
        istep_sync(1) = iopt
        CALL MPI_IBcast(istep_sync, 1)
        iopt = istep_sync(1)
        force=-force
        !-- Already-converged check on the very first geometry (same norm and
        !-- cutoff LBFGS uses internally: 2-norm(G) <= geo_opt%g_cutoff).
        !-- Avoids LBFGS's ~1 Bohr first trial step when restarting from a
        !-- converged geometry. g0 is identical on all ranks (force was
        !-- globally summed), so all ranks take the same branch.
        IF (first_pass) THEN
          first_pass=.FALSE.
          gnorm = DSQRT(DDOT(3*atom_t,g0,1,g0,1))
          IF (gnorm <= geo_opt%g_cutoff) THEN
            IF (.NOT. scf_converged) THEN
              CALL geo_unconfirmed(gnorm)
              GO TO 50
            ENDIF
            IF(IONODE)THEN
              WRITE(6,"(A)")repeat("*", 93)
              WRITE(6,"(A,1PE12.4,A,1PE12.4)") " INITIAL GEOMETRY ALREADY CONVERGED: GNORM = ", &
                    gnorm," <= GRAD_CUTOFF = ",geo_opt%g_cutoff
              WRITE(6,"(A)") " Skipping LBFGS; no geometry update performed."
              WRITE(6,"(A)")repeat("*", 93)
            ENDIF
            GO TO 50
          ENDIF
        ENDIF
        CALL tm_start(TM_GEO_UPDATE)   ! timing
        CALL LBFGS(3*atom_t,M,X0,etotal,G0,DIAGCO,DIAG,IPRINT,geo_opt%g_cutoff,XTOL,W,IFLAG,i_opt)
        IF(IFLAG.LE.0) THEN
          CALL tm_stop(TM_GEO_UPDATE)   ! timing
          IF (IFLAG == 0 .AND. .NOT. scf_converged) &
               CALL geo_unconfirmed(DSQRT(DDOT(3*atom_t,g0,1,g0,1)))
          GO TO 50
        END IF
        CALL cpu_time(g_end)
        CALL convert1dto3d(x0,3*atom_t,ATCO,3,NA_max,sp_t)
        DEALLOCATE(eigr,eigrxrhos,eigrxvps,eigr_pw)
        CALL exp_igrxfactor
        IF (gamma_point) THEN
          CALL ortho_gs(orb)
        ELSE
          CALL k_restart_ortho
        END IF
        energyold=etotal
        deallocate(force)
        CALL tm_stop(TM_GEO_UPDATE)   ! timing
        IF(iopt.GT.geo_opt%max_step) GO TO 50
      GO TO 20
  50  CONTINUE
  !//===========================================================
  !//  RESTART: write final geometry state on normal completion
  !//  (covers both LBFGS-converged and MAX_STEPS-exhausted exits;
  !//  the latter pairs the NEW geometry with the PREVIOUS geometry's
  !//  converged orb as a warm-start guess, not a doubly-converged
  !//  state -- expect a few SCF iterations on resume from that case)
  !//===========================================================
  IF (TASK_OPTION.EQ.'GEOMETRY_OPTIMIZATION') THEN
    IF (write_restart) THEN
      IF (IONODE .AND. debug) WRITE(*,*) "DEBUG: RESTART TRIGGER (GEO FINAL) at geometry step iopt=", iopt
      IF (gamma_point) THEN
        CALL restart_write_geoopt_state
      ELSE
        CALL restart_write_geo_k
      END IF
    ENDIF
  ENDIF
  !//===========================================================
  deallocate(atco,x0,g0,diag,w)
end subroutine geom_opt_lbfgs

! The forces are below GRAD_CUTOFF but belong to an unconverged SCF, so the
! geometry must not be reported as converged. L-BFGS cannot go on from here:
! its first step divides by the norm of the forces.
subroutine geo_unconfirmed(gnorm)
  USE kinds, ONLY: dp
  USE parallel_env, ONLY: ionode
  IMPLICIT NONE
  REAL(KIND=dp), INTENT(IN) :: gnorm
  IF (.NOT. ionode) RETURN
  WRITE(6,"(A)")repeat("*", 93)
  WRITE(6,"(A,1PE12.4)") " WARNING: GEOMETRY NOT CONFIRMED AS CONVERGED. GNORM = ", gnorm
  WRITE(6,"(A)") " The forces are below GRAD_CUTOFF, but the SCF is not converged. Allow more SCF"
  WRITE(6,"(A)") " steps and run again from this geometry."
  WRITE(6,"(A)")repeat("*", 93)
end subroutine geo_unconfirmed
END MODULE do_opt
