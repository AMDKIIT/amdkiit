MODULE restart_write_mod
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  ! Point-to-point traffic runs on active_comm (the CP group), so each group's
  ! rank 0 (cp_ionode) is the gather/scatter root and reads restart files.
  ! Only IONODE (world rank 0) writes files or prints.
  LOGICAL, SAVE :: mapgp_gathered_flag = .FALSE.   ! NEW: makes gather idempotent
  ! Set by maxruntime_reached, the same on every rank: the run must end now.
  LOGICAL, SAVE :: maxruntime_stop = .FALSE.
  CONTAINS

  !==========================================================================
  ! maxruntime_reached
  !--------------------------------------------------------------------------
  ! Purpose: true when the run is longer than RESTART: MAXRUNTIME (wall clock).
  !   The caller then leaves its loop; the task writes the restart and ends.
  !   The result is kept in maxruntime_stop for the outer loops.
  ! Arguments: step (in) iteration, MD step or k point, for the message.
  ! Parallelisation: collective. The longest time over all ranks of all CP
  !   groups decides, so every rank stops at the same iteration. Always false,
  !   without communication, if MAXRUNTIME is off, or if WRITE is off (TASK:
  !   BANDS has no restart file and does not need WRITE).
  !==========================================================================
  FUNCTION maxruntime_reached(step) RESULT(reached)
  USE kinds, ONLY: dp
  USE parallel_env, ONLY: cp_inter_grp, ionode, n_cp_grps
  USE run_control, ONLY: program_start_time, restart_maxruntime, TASK_OPTION, write_restart
  USE mympi, ONLY: MPI_GlobMaxR2s
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: step
  LOGICAL :: reached
  REAL(KIND=dp) :: elapsed

  reached = maxruntime_stop
  IF (reached .OR. restart_maxruntime <= 0.0_dp) RETURN
  IF (.NOT. write_restart .AND. TASK_OPTION /= 'BANDS') RETURN
  elapsed = tm_wtime() - program_start_time
  CALL MPI_GlobMaxR2s(elapsed)
  IF (n_cp_grps > 1) CALL MPI_GlobMaxR2s(elapsed, cp_inter_grp)
  reached = elapsed > restart_maxruntime
  maxruntime_stop = reached
  IF (reached .AND. ionode) WRITE(6,'(A,I0,A,F0.1,A,F0.1,A)') 'MAXRUNTIME reached at step ', step, &
       ': ', elapsed, ' s of wall time, limit ', restart_maxruntime, ' s. The run stops here.'
  END FUNCTION maxruntime_reached

  SUBROUTINE restart_write_wfopt_coeff
  USE kinds
  ! Phase 4: pull symbols from domain modules (was system_data_types facade).
  USE parallel_env, ONLY: cp_ionode, debug, ionode, ncpu
  USE run_control, ONLY: restart_nfiles, restart_write_count
  USE cell_types, ONLY: Ggridinfo, mapgp, mapgp_all, ngpw, ngpw_l
  USE electronic_state, ONLY: orb, nstate
  USE mympi
  IMPLICIT NONE

  INTEGER :: i, ip, slot
  COMPLEX(KIND=dp), ALLOCATABLE :: full_buf(:)
  COMPLEX(KIND=dp), ALLOCATABLE :: recv_buf(:)
  CHARACTER(LEN=200) :: filename
  CHARACTER(LEN=10)  :: slot_str
  INTEGER, PARAMETER :: restart_tag_base = 5000

  CALL tm_start(TM_RESTART_WRITE)   ! timing
  IF (cp_ionode) THEN
    ALLOCATE(full_buf(ngpw))
    ALLOCATE(recv_buf(MAXVAL(Ggridinfo(1,1:ncpu))))   ! big enough for any rank's slice
  ENDIF

  IF (IONODE) THEN
    !-- rotating slot number --
    IF (restart_nfiles == 0) THEN
      slot = restart_write_count + 1
    ELSE
      slot = MOD(restart_write_count, restart_nfiles) + 1
    ENDIF
    WRITE(slot_str,'(I0)') slot
    filename = './RESTART_WF/COEFFICIENT.'//trim(adjustl(slot_str))

    OPEN(UNIT=501,FILE=trim(filename),STATUS='UNKNOWN',FORM='UNFORMATTED')
  ENDIF

  DO i=1,NSTATE

    IF (cp_ionode) THEN
      ! own slice: place using own mapgp, not "first in line"
      full_buf(mapgp(1:ngpw_l)) = orb(1:ngpw_l,i)

      DO ip=2,ncpu
        CALL MPI_RecvC(recv_buf(1),Ggridinfo(1,ip),ip,restart_tag_base+i)
        ! we still need THAT rank's mapgp to know where each value goes --
        ! see note below, this line is a placeholder
         full_buf(mapgp_all(1:Ggridinfo(1,ip),ip)) = recv_buf(1:Ggridinfo(1,ip))
      ENDDO

      IF (IONODE) WRITE(501) full_buf(1:ngpw)
    ELSE
      CALL MPI_SendC(orb(1:ngpw_l,i),ngpw_l,1,restart_tag_base+i)
    ENDIF

  ENDDO

  IF (cp_ionode) DEALLOCATE(full_buf,recv_buf)
  IF (IONODE) THEN
    CLOSE(501)
    restart_write_count = restart_write_count + 1
    IF (debug) WRITE(*,*) "DEBUG: RESTART wrote ",trim(filename)," (slot ",slot,")"
  ENDIF

  CALL tm_stop(TM_RESTART_WRITE)   ! timing
  END SUBROUTINE restart_write_wfopt_coeff
  SUBROUTINE restart_gather_mapgp
  USE kinds
  ! Phase 4: pull symbols from domain modules (was system_data_types facade).
  USE parallel_env, ONLY: cp_ionode, debug, ionode, ncpu
  USE cell_types, ONLY: Ggridinfo, mapgp, mapgp_all, ngpw_l
  USE mympi
  IMPLICIT NONE
  INTEGER :: ip, maxlen
  INTEGER, PARAMETER :: mapgp_tag = 6000

  IF (mapgp_gathered_flag) RETURN        ! NEW: safe against being called twice
  mapgp_gathered_flag = .TRUE.           ! NEW

  maxlen = MAXVAL(Ggridinfo(1,1:ncpu))

  IF (cp_ionode) THEN
    ALLOCATE(mapgp_all(maxlen,ncpu))
    mapgp_all = 0
    mapgp_all(1:ngpw_l,1) = mapgp(1:ngpw_l)
    DO ip=2,ncpu
      CALL MPI_RecvI(mapgp_all(1,ip),Ggridinfo(1,ip),ip,mapgp_tag)
    ENDDO
    IF (debug .AND. IONODE) WRITE(*,*) "DEBUG: RESTART mapgp gathered for all ",ncpu," ranks."
     DO ip=1,ncpu
      IF (debug .AND. IONODE) WRITE(*,*) "DEBUG: mapgp_all rank=",ip," min=",MINVAL(mapgp_all(1:Ggridinfo(1,ip),ip)), &
                 " max=",MAXVAL(mapgp_all(1:Ggridinfo(1,ip),ip))
    ENDDO
  ELSE
    CALL MPI_SendI(mapgp(1:ngpw_l),ngpw_l,1,mapgp_tag)
  ENDIF

  END SUBROUTINE restart_gather_mapgp

  ! The plane-wave set changed. The next gather must rebuild mapgp_all.
  SUBROUTINE restart_mapgp_reset()
    USE cell_types, ONLY: mapgp_all
    IMPLICIT NONE
    mapgp_gathered_flag = .FALSE.
    IF (ALLOCATED(mapgp_all)) DEALLOCATE(mapgp_all)
  END SUBROUTINE restart_mapgp_reset

  SUBROUTINE restart_read_wfopt_coeff        ! NEW
  USE kinds
  ! Phase 4: pull symbols from domain modules (was system_data_types facade).
  USE parallel_env, ONLY: cp_ionode, debug, ionode, ncpu
  USE run_control, ONLY: restart_read_slot
  USE cell_types, ONLY: Ggridinfo, mapgp, mapgp_all, ngpw, ngpw_l
  USE electronic_state, ONLY: orb, nstate
  USE mympi
  IMPLICIT NONE

  INTEGER :: i, ip
  COMPLEX(KIND=dp), ALLOCATABLE :: full_buf(:)
  COMPLEX(KIND=dp), ALLOCATABLE :: send_buf(:)
  CHARACTER(LEN=200) :: filename
  CHARACTER(LEN=10)  :: slot_str
  INTEGER, PARAMETER :: restart_tag_base = 5000

  WRITE(slot_str,'(I0)') restart_read_slot
  filename = './RESTART_WF/COEFFICIENT.'//trim(adjustl(slot_str))

  IF (cp_ionode) THEN
    ALLOCATE(full_buf(ngpw))
    ALLOCATE(send_buf(MAXVAL(Ggridinfo(1,1:ncpu))))
    OPEN(UNIT=502,FILE=trim(filename),STATUS='OLD',FORM='UNFORMATTED')
    IF (debug .AND. IONODE) WRITE(*,*) "DEBUG: RESTART reading ",trim(filename)
  ENDIF

  DO i=1,NSTATE

    IF (cp_ionode) THEN
      READ(502) full_buf(1:ngpw)

      ! own slice, via own mapgp
      orb(1:ngpw_l,i) = full_buf(mapgp(1:ngpw_l))

      DO ip=2,ncpu
        send_buf(1:Ggridinfo(1,ip)) = full_buf(mapgp_all(1:Ggridinfo(1,ip),ip))
        CALL MPI_SendC(send_buf(1:Ggridinfo(1,ip)),Ggridinfo(1,ip),ip,restart_tag_base+i)
      ENDDO
    ELSE
      CALL MPI_RecvC(orb(1:ngpw_l,i),ngpw_l,1,restart_tag_base+i)
    ENDIF

  ENDDO

  IF (cp_ionode) THEN
    CLOSE(502)
    DEALLOCATE(full_buf,send_buf)
    IF (debug .AND. IONODE) WRITE(*,*) "DEBUG: RESTART read complete: ",trim(filename)
  ENDIF

  END SUBROUTINE restart_read_wfopt_coeff
    SUBROUTINE restart_write_geoopt_state
  USE kinds
  ! Phase 4: pull symbols from domain modules (was system_data_types facade).
  USE parallel_env, ONLY: cp_ionode, debug, ionode, ncpu
  USE run_control, ONLY: restart_nfiles, restart_write_count
  USE cell_types, ONLY: Ggridinfo, mapgp, mapgp_all, ngpw, ngpw_l
  USE electronic_state, ONLY: orb, nstate
  USE ions_types, ONLY: atco
  USE mympi
  IMPLICIT NONE

  INTEGER :: i, ip, slot
  COMPLEX(KIND=dp), ALLOCATABLE :: full_buf(:)
  COMPLEX(KIND=dp), ALLOCATABLE :: recv_buf(:)
  CHARACTER(LEN=200) :: filename_coeff, filename_coord
  CHARACTER(LEN=10)  :: slot_str
  INTEGER, PARAMETER :: restart_tag_base = 5000

  CALL tm_start(TM_RESTART_WRITE)   ! timing
  IF (IONODE) THEN
    IF (restart_nfiles == 0) THEN
      slot = restart_write_count + 1
    ELSE
      slot = MOD(restart_write_count, restart_nfiles) + 1
    ENDIF
    WRITE(slot_str,'(I0)') slot
    filename_coeff = './RESTART_GEO/COEFFICIENT.'//trim(adjustl(slot_str))
    filename_coord = './RESTART_GEO/COORDINATE.'//trim(adjustl(slot_str))

    OPEN(UNIT=503,FILE=trim(filename_coeff),STATUS='UNKNOWN',FORM='UNFORMATTED')
  ENDIF
  IF (cp_ionode) THEN
    ALLOCATE(full_buf(ngpw))
    ALLOCATE(recv_buf(MAXVAL(Ggridinfo(1,1:ncpu))))
  ENDIF

  !-- coefficient part: same proven scatter pattern as restart_write_wfopt_coeff --
  DO i=1,NSTATE
    IF (cp_ionode) THEN
      full_buf(mapgp(1:ngpw_l)) = orb(1:ngpw_l,i)
      DO ip=2,ncpu
        CALL MPI_RecvC(recv_buf(1),Ggridinfo(1,ip),ip,restart_tag_base+i)
        full_buf(mapgp_all(1:Ggridinfo(1,ip),ip)) = recv_buf(1:Ggridinfo(1,ip))
      ENDDO
      IF (IONODE) WRITE(503) full_buf(1:ngpw)
    ELSE
      CALL MPI_SendC(orb(1:ngpw_l,i),ngpw_l,1,restart_tag_base+i)
    ENDIF
  ENDDO

  !-- coordinate part: ATCO already identical on every rank, IONODE writes it directly --
  IF (cp_ionode) DEALLOCATE(full_buf,recv_buf)
  IF (IONODE) THEN
    CLOSE(503)

    OPEN(UNIT=504,FILE=trim(filename_coord),STATUS='UNKNOWN',FORM='UNFORMATTED')
    WRITE(504) ATCO
    CLOSE(504)

    restart_write_count = restart_write_count + 1
    IF (debug) WRITE(*,*) "DEBUG: RESTART (GEO) wrote ",trim(filename_coeff)," and ",trim(filename_coord)," (slot ",slot,")"
  ENDIF

  CALL tm_stop(TM_RESTART_WRITE)   ! timing
  END SUBROUTINE restart_write_geoopt_state


  SUBROUTINE restart_read_geoopt_state
  USE kinds
  ! Phase 4: pull symbols from domain modules (was system_data_types facade).
  USE parallel_env, ONLY: cp_ionode, debug, ionode, ncpu
  USE run_control, ONLY: restart_read_slot
  USE cell_types, ONLY: Ggridinfo, mapgp, mapgp_all, ngpw, ngpw_l
  USE electronic_state, ONLY: orb, nstate
  USE ions_types, ONLY: atco, na_max, sp_t
  USE mympi
  IMPLICIT NONE

  INTEGER :: i, ip
  COMPLEX(KIND=dp), ALLOCATABLE :: full_buf(:)
  COMPLEX(KIND=dp), ALLOCATABLE :: send_buf(:)
  CHARACTER(LEN=200) :: filename_coeff, filename_coord
  CHARACTER(LEN=10)  :: slot_str
  INTEGER, PARAMETER :: restart_tag_base = 5000
  INTEGER :: rst_ok(1)
  LOGICAL :: fex_coord, fex_coeff

  fex_coord = .FALSE.
  fex_coeff = .FALSE.
  WRITE(slot_str,'(I0)') restart_read_slot
  filename_coeff = './RESTART_GEO/COEFFICIENT.'//trim(adjustl(slot_str))
  filename_coord = './RESTART_GEO/COORDINATE.'//trim(adjustl(slot_str))

  !-- existence check on each group root, result broadcast so ALL ranks stop together
  !-- (avoids one rank aborting inside OPEN while the others hang in MPI)
  rst_ok(1) = 0
  IF (cp_ionode) THEN
    INQUIRE(FILE=trim(filename_coord), EXIST=fex_coord)
    INQUIRE(FILE=trim(filename_coeff), EXIST=fex_coeff)
    IF (fex_coord .AND. fex_coeff) rst_ok(1) = 1
  ENDIF
  CALL MPI_IBcast(rst_ok,1)
  IF (rst_ok(1) == 0) THEN
    IF (IONODE) THEN
      WRITE(*,*) "ERROR: geometry restart file(s) not found:"
      WRITE(*,*) "   ", trim(filename_coeff), "  exists = ", fex_coeff
      WRITE(*,*) "   ", trim(filename_coord), "  exists = ", fex_coord
    ENDIF
    STOP
  ENDIF

  !-- coordinate part first: each group root reads, broadcasts within its group --
  IF (cp_ionode) THEN
    OPEN(UNIT=504,FILE=trim(filename_coord),STATUS='OLD',FORM='UNFORMATTED')
    READ(504) ATCO
    CLOSE(504)
    IF (debug .AND. IONODE) WRITE(*,*) "DEBUG: RESTART (GEO) read ",trim(filename_coord)
  ENDIF
  CALL MPI_RBcast(ATCO,3*NA_MAX*sp_t)

  !-- coefficient part: same proven gather-then-scatter pattern as restart_read_wfopt_coeff --
  IF (cp_ionode) THEN
    ALLOCATE(full_buf(ngpw))
    ALLOCATE(send_buf(MAXVAL(Ggridinfo(1,1:ncpu))))
    OPEN(UNIT=503,FILE=trim(filename_coeff),STATUS='OLD',FORM='UNFORMATTED')
    IF (debug .AND. IONODE) WRITE(*,*) "DEBUG: RESTART (GEO) reading ",trim(filename_coeff)
  ENDIF

  DO i=1,NSTATE
    IF (cp_ionode) THEN
      READ(503) full_buf(1:ngpw)
      orb(1:ngpw_l,i) = full_buf(mapgp(1:ngpw_l))
      DO ip=2,ncpu
        send_buf(1:Ggridinfo(1,ip)) = full_buf(mapgp_all(1:Ggridinfo(1,ip),ip))
        CALL MPI_SendC(send_buf(1:Ggridinfo(1,ip)),Ggridinfo(1,ip),ip,restart_tag_base+i)
      ENDDO
    ELSE
      CALL MPI_RecvC(orb(1:ngpw_l,i),ngpw_l,1,restart_tag_base+i)
    ENDIF
  ENDDO

  IF (cp_ionode) THEN
    CLOSE(503)
    DEALLOCATE(full_buf,send_buf)
    IF (debug .AND. IONODE) WRITE(*,*) "DEBUG: RESTART (GEO) read complete: ",trim(filename_coeff)," and ",trim(filename_coord)
  ENDIF

  END SUBROUTINE restart_read_geoopt_state
END MODULE restart_write_mod
