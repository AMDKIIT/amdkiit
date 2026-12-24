MODULE molecular_dynamics
  USE timers   ! timing report; no effect on results

CONTAINS

SUBROUTINE bomd
USE kinds
USE mympi
USE max_parameter_pp
USE constants
USE parallel_env, ONLY: debug, ionode
USE run_control, ONLY: temperature, md, maxmd, time_step_fs, time_step, use_mts, mts_timestep_factor, dav, &
     write_restart
USE scf_davidson_md_mod, ONLY: scf_davidson_md
USE electronic_state, ONLY: use_ace, status_ace, hfx_scale, etotal, orb
USE ions_types, ONLY: atco, ndof, atom_t, atvel, na_max, sp_t, atke, v1_sinr, v2_sinr, temp_inst, &
     force, atpe, atte, eigr, eigrxrhos, eigrxvps, eigr_pw
USE yamlread
USE random 
USE exp_igr
USE wfn_initialize
USE md_tools
USE do_opt
USE cell_types, ONLY: gamma_point
USE wfn_opt_k_mod, ONLY: wfn_opt_k
USE restart_k, ONLY: k_restart_ortho, restart_write_wf_k
USE restart_write_mod, ONLY: maxruntime_reached, restart_write_wfopt_coeff
USE update_sinr
USE update_velver
USE mts_respa_module, ONLY: set_mts_level
USE wfn_extrapolate, ONLY: wfn_extrapolate_init, wfn_extrapolate_store, &
     wfn_extrapolate_predict, wfn_extrapolate_free

IMPLICIT NONE
INTEGER :: imd, ia, is, iat, minmd, loopimd
REAL(KIND=dp) :: tcpu0,tcpu1
LOGICAL :: fexist

INTEGER :: mts_n
LOGICAL :: mts_large_step
REAL(KIND=dp), ALLOCATABLE :: force_low(:,:,:)
REAL(KIND=dp), ALLOCATABLE :: force_high(:,:,:)

!=======================================================================
! INITIALIZATION
!=======================================================================

fexist = .FALSE.

temperature= md%temperature 
maxmd= md%max_step
time_step_fs= md%time_step  

! Convert timestep from fs to atomic units
time_step=time_step_fs/au_to_fs !convert time step to au

   CALL cpu_time(tcpu0)

   CALL get_com(com,atco)

   IF(md%use_sinr)THEN
        ndof=3*atom_t   !IF SINR
   ELSE
        ndof=3*atom_t-3 
   ENDIF

   ALLOCATE(atvel(3,na_max,sp_t)) 
   imd=0
!=======================================================================
! SINR INITIALIZATION
!=======================================================================
   IF(md%use_sinr)CALL init_sinr  ! IF SINR
   
   CALL init_vel(ndof,temperature,atvel,atke)
   IF(md%use_sinr)THEN
        INQUIRE(file='SINR_MD',exist=fexist)
        IF (debug) WRITE(*,*) "DEBUG: ",fexist
        IF(.NOT.fexist)THEN
          CALL vel_sinr(atvel,v1_sinr,v2_sinr) !IF SINR
        ELSE
          IF(ionode)OPEN(601,FILE="SINR_MD",status='OLD')
          CALL read_sinr_info(v1_sinr,v2_sinr,esinr)
          IF (ionode .AND. debug) WRITE(*,*) "DEBUG: read from file | ",esinr
          CLOSE(601)
        ENDIF
   ENDIF

   CALL temp_ke(ndof,atvel,temp_inst,atke)

   IF(md%use_sinr)CALL sinr_cons(v1_sinr,atvel,esinr)  !IF SINR
          IF (ionode .AND. debug) WRITE(*,*) "DEBUG: ",esinr

   IF(IONODE)write(*,"(A)")repeat("-", 93)
   IF(ionode)WRITE(*,"(3A)")repeat(" ",36),"FORCES INITIALIZATION",repeat(" ",36)
   IF(IONODE)write(*,"(A)")repeat("-", 93)
   IF(IONODE)WRITE(*,'(A5,A19,A25,A25,A18)')"ITER","KS ENERGY","ENERGY CHANGE","MAX. GRADIENT","CPU TIME (ms)"

!=======================================================================
! ALLOCATE MTS FORCE ARRAYS
!=======================================================================
IF(use_mts)THEN
   ALLOCATE(force_low(3,na_max,sp_t))
   ALLOCATE(force_high(3,na_max,sp_t))
ENDIF

!-----------------------------------------------------------------------
! LOW LEVEL FORCE
!-----------------------------------------------------------------------
   CALL tm_start(TM_MD_INIT)   ! timing
   CALL wfn_extrapolate_init()
   IF (use_mts) CALL set_mts_level('LOW')
   if(use_ace)status_ace=.true. !SM
   IF (dav%solver == 'davidson') THEN
     CALL scf_davidson_md(imd)
   ELSE
     IF (gamma_point) THEN
       CALL wfn_opt(imd)
     ELSE
       CALL wfn_opt_k(imd)
     END IF
   END IF
   IF (use_mts) THEN
     CALL wfn_extrapolate_store('LOW')
   ELSE
     CALL wfn_extrapolate_store('ONE')
   END IF
   CALL MPI_GlobSumR2(force,3*NA_MAX*sp_t)
   IF (use_mts) THEN
      force_low = force
      ! initialization step: treat as a large step so HIGH is evaluated once at t=0
      CALL set_mts_level('HIGH')
      if(use_ace)status_ace=.false. !SM
      IF (dav%solver == 'davidson') THEN
        CALL scf_davidson_md(imd)
      ELSE
        IF (gamma_point) THEN
          CALL wfn_opt(imd)
        ELSE
          CALL wfn_opt_k(imd)
        END IF
      END IF
      CALL wfn_extrapolate_store('HIGH')
      CALL MPI_GlobSumR2(force,3*NA_MAX*sp_t)
      force_high = force
      mts_n = mts_timestep_factor
      force = force_high*mts_n - force_low*(mts_n - 1)
   ENDIF
   CALL tm_stop(TM_MD_INIT)   ! timing
!############################## FORCE CALCULATION (INITIALIZATION) ##############################
!   CALL wfn_opt(imd)
!   CALL MPI_GlobSumR2(force,3*NA_MAX*sp_t)
!############################## FORCE CALCULATION ##############################
  
   IF(IONODE)write(*,"(A)")repeat("-", 93)
   IF(ionode)WRITE(*,"(3A)")repeat(" ",32),"END OF FORCES INITIALIZATION",repeat(" ",32)
  
   atpe=etotal 
   atte=atke+atpe

IF(IONODE.AND.md%use_sinr)THEN
        write(*,"(A)")repeat("=", 93)
        write(*,"(3A)")repeat(" ",19),"THERMOSTAT: Stochastic Iso-kinetic Nose-Hoover (RESPA)",repeat(" ",20)
ENDIF
   CALL cpu_time(tcpu1)

 IF(IONODE)THEN
    CALL write_md_force(atco,force)
    write(6,"(A)")repeat("=", 93)
     CALL write_md_trajectory(imd,atom_t,atco,atvel)
     CALL write_md_energy(imd,temp_inst,etotal,atte,tcpu1-tcpu0)
     IF(md%use_sinr)CALL write_md_sinr(imd,v1_sinr,v2_sinr,esinr) !IF SINR

     WRITE(6,'(A,T50,F8.2,A8)') ' TIME FOR INITIALIZATION:',tcpu1-tcpu0,' SECONDS'
     write(6,"(A)")repeat("=", 93)
     WRITE(6,"(3A)")repeat(" ",32), "MOLECULAR DYNAMICS SIMULATION",repeat(" ",32)
     write(6,"(A)")repeat("=", 93)
     WRITE(6,'(A,T50,F8.2,A8)') "TEMPERATURE:", temp_inst, ' K'
     WRITE(6,'(A,T50,F8.2,A8)') "MD TIME STEP:", time_step, ' A.U.'
     WRITE(6,'(A,T50,I8)') "NUMBER OF MD STEP :", maxmd
     WRITE(6,'(A,T50,I8)') "DEGREES OF FREEDOM :", ndof
     write(6,"(A)")repeat("=", 93)
 ENDIF

     minmd=imd+1 ! START MD STEP

     DO loopimd=minmd,maxmd

     ! Between two steps, so that the trajectory files end with a complete step.
     IF (maxruntime_reached(imd)) EXIT

     CALL cpu_time(tcpu0)
     CALL tm_start(TM_MD_STEP)   ! timing

     imd=imd+1

     IF(md%use_sinr)CALL sinrup(atvel,v1_sinr,v2_sinr) ! IF SINR

     IF(md%use_sinr)THEN
             CALL velup_sinr(atvel,v1_sinr,force)    ! IF SINR
     ELSE
             CALL velup_velver(atvel,force)
     ENDIF
     
     IF(md%use_sinr)THEN
             CALL posup_sinr(atco,atvel,v2_sinr)   ! IF SINR
     ELSE
             CALL posup_velver(atco,atvel)
     ENDIF

     CALL shift_com(com,atco)

!###################### FORCE CALCULATION #######################!
     IF(IONODE)WRITE(*,'(A5,A19,A25,A25,A18)')"ITER","KS ENERGY","ENERGY CHANGE","MAX. GRADIENT","CPU TIME (ms)"
     DEALLOCATE(eigr,eigrxrhos,eigrxvps,eigr_pw)
     CALL exp_igrxfactor
     IF (gamma_point) THEN
       CALL ortho_gs(orb)
     ELSE
       CALL k_restart_ortho()
     END IF
     CALL tm_start(TM_MD_ELEC)   ! timing

     IF (use_mts) CALL set_mts_level('LOW')
     if(use_ace)status_ace=.true.
     IF (use_mts) THEN
       CALL tm_start(TM_MD_EXTRAP)
     CALL wfn_extrapolate_predict('LOW')
     CALL tm_stop(TM_MD_EXTRAP)
     ELSE
       CALL tm_start(TM_MD_EXTRAP)
     CALL wfn_extrapolate_predict('ONE')
     CALL tm_stop(TM_MD_EXTRAP)
     END IF
     IF (dav%solver == 'davidson') THEN
       CALL scf_davidson_md(imd)
     ELSE
       IF (gamma_point) THEN
         CALL wfn_opt(imd)
       ELSE
         CALL wfn_opt_k(imd)
       END IF
     END IF
     IF (use_mts) THEN
       CALL tm_start(TM_MD_EXTRAP)
     CALL wfn_extrapolate_store('LOW')
     CALL tm_stop(TM_MD_EXTRAP)
     ELSE
       CALL tm_start(TM_MD_EXTRAP)
     CALL wfn_extrapolate_store('ONE')
     CALL tm_stop(TM_MD_EXTRAP)
     END IF
     CALL MPI_GlobSumR2(force,3*NA_MAX*sp_t)

     IF (use_mts) THEN
        force_low = force
        mts_large_step = (MOD(imd, mts_timestep_factor) == 0)
        IF (mts_large_step) THEN
           CALL set_mts_level('HIGH')
           if(use_ace)status_ace=.false. !SM
           CALL tm_start(TM_MD_EXTRAP)
     CALL wfn_extrapolate_predict('HIGH')
     CALL tm_stop(TM_MD_EXTRAP)
           IF (dav%solver == 'davidson') THEN
             CALL scf_davidson_md(imd)
           ELSE
             IF (gamma_point) THEN
               CALL wfn_opt(imd)
             ELSE
               CALL wfn_opt_k(imd)
             END IF
           END IF
           CALL tm_start(TM_MD_EXTRAP)
     CALL wfn_extrapolate_store('HIGH')
     CALL tm_stop(TM_MD_EXTRAP)
           CALL MPI_GlobSumR2(force,3*NA_MAX*sp_t)
           force_high = force
           mts_n = mts_timestep_factor
           force = force_high*mts_n - force_low*(mts_n - 1)
        ELSE
           force = force_low
        ENDIF
     ENDIF
     CALL tm_stop(TM_MD_ELEC)   ! timing
!###################### FORCE CALCULATION #######################!

     IF(md%use_sinr)THEN
             CALL velup_sinr(atvel,v1_sinr,force)    ! IF SINR
     ELSE
             CALL velup_velver(atvel,force)
     ENDIF

     IF(md%use_sinr)CALL sinrup(atvel,v1_sinr,v2_sinr)  ! IF SINR

     CALL temp_ke(ndof,atvel,temp_inst,atke)

     IF(md%use_sinr)CALL sinr_cons(v1_sinr,atvel,esinr)  ! IF SINR
    
     atpe=etotal
     atte=atke+atpe

     CALL cpu_time(tcpu1)
    
     !print*,"TEMP=",TEMP_inst
     CALL tm_start(TM_MD_IO)   ! timing
     IF(ionode)THEN
        CALL write_md_force(atco,force)
        CALL write_md_info(imd,temp_inst,atpe,atte,tcpu1-tcpu0)
        CALL write_md_trajectory(imd,atom_t,atco,atvel)
        CALL write_md_energy(imd,temp_inst,atpe,atte,tcpu1-tcpu0)
        IF(md%use_sinr)CALL write_md_sinr(imd,v1_sinr,v2_sinr,esinr) !IF SINR
     ENDIF
     CALL tm_stop(TM_MD_IO)   ! timing
     CALL tm_stop(TM_MD_STEP)   ! timing
     CALL tm_lap(TM_MD_STEP, imd)   ! timing trace (level 3)
   ENDDO !MD_LOOP

   ! Orbitals of the last step, at the end of the run or after MAXRUNTIME.
   IF (write_restart) THEN
     IF (gamma_point) THEN
       CALL restart_write_wfopt_coeff
     ELSE
       CALL restart_write_wf_k
     END IF
   END IF

   CALL wfn_extrapolate_free()
   DEALLOCATE(atvel,force,atco)
   IF(md%use_sinr)DEALLOCATE(v1_sinr,v2_sinr) !debug by paramita

END SUBROUTINE bomd

END MODULE molecular_dynamics
