MODULE gradient
  USE timers   ! timing report (tm_start/tm_stop); no effect on results

     CONTAINS

     subroutine forces
     USE cell_types, ONLY: NGPW_l, g0_stat
     USE electronic_state, ONLY: NSTATE, occ, dorb, orb
     USE constants
     USE wfn_initialize
     USE mympi
     USE kinds
     IMPLICIT NONE
     INTEGER I,J
     REAL(kind=dp) GAM(NSTATE,NSTATE),FSC(NSTATE)

  CALL tm_start(TM_FORCES)   ! timing
            DO I=1,NSTATE
              IF(occ(I).EQ.0.D0) THEN
                FSC(I)=0.D0
              ELSE
                FSC(I)=1.D0
              ENDIF
            ENDDO
         
            CALL gamma_overlap_os(NGPW_l,NSTATE,NSTATE,GAM,dorb,orb)             
            CALL MPI_GlobSumR2(GAM,NSTATE*NSTATE)

             DO J=1,NSTATE
               DO I=1,NSTATE
                 GAM(I,J)=FSC(I)*FSC(J)*GAM(I,J)
               ENDDO
             ENDDO
            CALL DGEMM('N','N',2*NGPW_L,NSTATE,NSTATE,-1.0D0,orb(1,1),2*NGPW_L,GAM(1,1),NSTATE,1.0D0,dorb(1,1),2*NGPW_L)
            IF(g0_stat) CALL clean_g0_imag(dorb,NSTATE,NGPW_L)
            CALL eval_GMAX(dorb)
  CALL tm_stop(TM_FORCES)   ! timing
     end subroutine

     SUBROUTINE eval_GMAX(dorb)
     USE kinds
     USE run_control, ONLY: CONVWF
     USE cell_types, ONLY: NGPW_L, NGpw
     USE electronic_state, ONLY: nstate, occ, gmax, gnorm
     USE mympi
     USE wfn_initialize
     IMPLICIT NONE

       INTEGER NOCC,I,IIABS
       complex(DP) dorb(NGPW_L,nstate) !//1)
          NOCC=0
          DO I=1,NSTATE
            IF(occ(I).GT.1.D-5) NOCC=NOCC+1
          ENDDO
          IIABS=IZAMAX(NOCC*NGPW_L,dorb,1)
          gmax=CDABS(ZGIVE(dorb(1,1),IIABS))
          gnorm=0.0D0
          DO I=1,NOCC
              gnorm=gnorm+gamma_dot(NGPW_L,dorb(1,I),dorb(1,I))
          ENDDO

          CALL MPI_GlobSumR2s(gnorm)
          CALL MPI_GlobMaxR2s(gmax) 
          CALL CHK_CNVGRAD(CONVWF,gmax)
       gnorm=DSQRT(gnorm/DBLE(NOCC*NGpw))
        
      END SUBROUTINE eval_GMAX

      FUNCTION ZGIVE(A,N)
      IMPLICIT NONE
      COMPLEX*16 ZGIVE
      INTEGER    N
      COMPLEX*16 A(N)
      ZGIVE=A(N)
      RETURN
      END

      FUNCTION IZAMAX(N,A,INC)
      USE kinds
      IMPLICIT NONE
      INTEGER IZAMAX
      INTEGER    N,INC
      COMPLEX*16 A(*)
      INTEGER    I,II
      REAL(kind=dp)     XMAX,Y
      IZAMAX=0
      XMAX=-1.0D0
      DO I=1,N
        II=(I-1)*INC+1
        Y=ABS(A(II))
        IF(Y.GT.XMAX) THEN
          XMAX=Y
          IZAMAX=I
        ENDIF
      ENDDO
      RETURN
      END

     !***********************************************************************
     SUBROUTINE CHK_CNVGRAD(CONV_WF, GMAX)
     !    == CHECK IF WAVEFUNCTION IS CONVERGED BASED ON GRADIENT         ==
     USE kinds
     USE run_control, ONLY: wf_opt
     USE constants

     IMPLICIT NONE     
     LOGICAL,INTENT(INOUT) ::CONV_WF
     REAL(kind=dp) ::GMAX

     IF(GMAX.LT.wf_opt%g_cutoff) THEN
      CONV_WF=.TRUE.
     ELSE
      CONV_WF=.FALSE.
     ENDIF

     RETURN
     END
     !***********************************************************************
     SUBROUTINE CHK_TFOR(WFSTEP,GMAX)
     USE kinds
     USE run_control, ONLY: wf_opt, TFOR
     USE electronic_state, ONLY: E_OLD, etotal
     USE constants
     IMPLICIT NONE
     LOGICAL CALSTE,TNOFOR
     REAL(kind=dp)  GMAX,d_etotal
     INTEGER WFSTEP

      !IF (WFSTEP.EQ.1) THEN
      !   E_OLD=0.0
         !CALSTE = .FALSE.
      !   TFOR   = .FALSE.
      !   TNOFOR = .FALSE.       ! Based on energy change
      !ELSE if(GMAX.LT.(3*wf_opt%g_cutoff)) THEN!.AND. .NOT.(ABS(etotal-E_old).GT.0.0000)) then!TOLREL*TOLFOR*DELAST)!TOLREL*TOLFOR*TOLOG .AND. .NOT.TNOFOR) THEN
         !CALSTE = TPRCP
      !   TFOR   = .TRUE.
      !   E_OLD = etotal
      !write(6,*)tfor,e_old
      !ENDIF
     ! write(6,*)"#",tfor,GMAX,3*chk_wf,(ABS(etotal-E_old).GT.0.0000)
      !`E_OLD = etotal

      !===========
       IF (WFSTEP.EQ.1) THEN
   E_OLD=0.0
   TNOFOR = .FALSE.
ENDIF
IF (GMAX.LT.(3*wf_opt%g_cutoff)) THEN
   TFOR   = .TRUE.
   E_OLD = etotal
ELSE
   TFOR = .FALSE.
ENDIF

      !===========
     RETURN
     END 

END MODULE gradient
