! -----------------------------------------------------------------------------
! Origin: adapted from CPMD (https://github.com/CPMD-code), MIT License.
! MPI wrappers and CP-group split modelled on CPMD parallel helpers;
! MPI_trans is taken from CPMD.
! -----------------------------------------------------------------------------
! Rank arguments of these wrappers are 1-based (1..ncpu) to match the rest of
! AMDKIIT; they are converted to 0-based MPI ranks here. Unless stated
! otherwise, every wrapper works on active_comm, which is the caller's CP group
! after set_cp_groups. Every MPI error aborts all ranks via mpi_check.
! -----------------------------------------------------------------------------
MODULE mympi
  USE, INTRINSIC :: iso_fortran_env, ONLY: error_unit
  USE mpi, ONLY: MPI_COMM_WORLD, MPI_SUCCESS, MPI_ERRORS_RETURN, &
                 MPI_MAX_ERROR_STRING, MPI_STATUS_SIZE, &
                 MPI_INTEGER, MPI_DOUBLE_PRECISION, MPI_DOUBLE_COMPLEX, MPI_BYTE, &
                 MPI_SUM, MPI_MAX, MPI_MIN, &
                 MPI_INIT, MPI_FINALIZE, MPI_ABORT, &
                 MPI_COMM_SIZE, MPI_COMM_RANK, MPI_COMM_SPLIT, MPI_COMM_SET_ERRHANDLER, &
                 MPI_ERROR_STRING, MPI_BARRIER, MPI_BCAST, MPI_ALLREDUCE, MPI_ALLGATHER, &
                 MPI_ALLTOALL, MPI_SEND, MPI_RECV, MPI_ISEND, MPI_WAIT
  USE timers, ONLY: tm_start, tm_stop, TM_MPI_ALLREDUCE, TM_MPI_BCAST, TM_MPI_ALLTOALL, &
                    TM_MPI_P2P, TM_MPI_ALLGATHER, TM_MPI_BARRIER
  IMPLICIT NONE

  PRIVATE :: tm_start, tm_stop, TM_MPI_ALLREDUCE, TM_MPI_BCAST, TM_MPI_ALLTOALL, &
             TM_MPI_P2P, TM_MPI_ALLGATHER, TM_MPI_BARRIER
  PRIVATE :: error_unit, MPI_COMM_WORLD, MPI_SUCCESS, MPI_ERRORS_RETURN, &
             MPI_MAX_ERROR_STRING, MPI_STATUS_SIZE, &
             MPI_INTEGER, MPI_DOUBLE_PRECISION, MPI_DOUBLE_COMPLEX, MPI_BYTE, &
             MPI_SUM, MPI_MAX, MPI_MIN, &
             MPI_INIT, MPI_FINALIZE, MPI_ABORT, &
             MPI_COMM_SIZE, MPI_COMM_RANK, MPI_COMM_SPLIT, MPI_COMM_SET_ERRHANDLER, &
             MPI_ERROR_STRING, MPI_BARRIER, MPI_BCAST, MPI_ALLREDUCE, MPI_ALLGATHER, &
             MPI_ALLTOALL, MPI_SEND, MPI_RECV, MPI_ISEND, MPI_WAIT
  PRIVATE :: mpi_check

INTEGER, SAVE :: active_comm

CONTAINS

  SUBROUTINE mpi_check(i_err, where)
  INTEGER, INTENT(IN) :: i_err
  CHARACTER(LEN=*), INTENT(IN) :: where
  CHARACTER(LEN=MPI_MAX_ERROR_STRING) :: msg
  INTEGER :: rank, msg_len, i_err2
  IF (i_err == MPI_SUCCESS) RETURN
  rank = -1
  msg = ''
  msg_len = 0
  CALL MPI_COMM_RANK(MPI_COMM_WORLD, rank, i_err2)
  CALL MPI_ERROR_STRING(i_err, msg, msg_len, i_err2)
  WRITE(error_unit,'(A,I0,4A)') 'ERROR: MPI failure on world rank ', rank, &
       ' in ', where, ': ', msg(1:msg_len)
  FLUSH(error_unit)
  CALL MPI_ABORT(MPI_COMM_WORLD, 1, i_err2)
  END SUBROUTINE mpi_check



  SUBROUTINE mympi_abort(message)
  CHARACTER(LEN=*), INTENT(IN) :: message
  INTEGER :: rank, i_err
  rank = -1
  CALL MPI_COMM_RANK(MPI_COMM_WORLD, rank, i_err)
  WRITE(error_unit,'(A,I0,2A)') 'ERROR on world rank ', rank, ': ', message
  FLUSH(error_unit)
  CALL MPI_ABORT(MPI_COMM_WORLD, 1, i_err)
  END SUBROUTINE mympi_abort



  SUBROUTINE MPI_Start()
  INTEGER :: i_err
  CALL mpi_init(i_err)
  CALL mpi_check(i_err, 'MPI_Init')
  ! Return error codes instead of the default fatal handler so that
  ! mpi_check can report them; split communicators inherit this.
  CALL MPI_COMM_SET_ERRHANDLER(MPI_COMM_WORLD, MPI_ERRORS_RETURN, i_err)
  CALL mpi_check(i_err, 'MPI_Comm_set_errhandler')
  active_comm = MPI_COMM_WORLD
  END SUBROUTINE MPI_Start




  SUBROUTINE MPI_Stop()
  INTEGER :: i_err
  call MPI_FINALIZE(i_err)
  CALL mpi_check(i_err, 'MPI_Finalize')
  END SUBROUTINE MPI_Stop




  SUBROUTINE MPI_get_ncpu(ncpu)
  INTEGER :: ncpu, i_err
  ncpu=1
   CALL MPI_COMM_SIZE(active_comm,ncpu,i_err)
  CALL mpi_check(i_err, 'MPI_get_ncpu')
  END SUBROUTINE MPI_get_ncpu




  SUBROUTINE MPI_get_cpuid(icpu)
  INTEGER :: icpu, i_err
  icpu=0
  CALL  MPI_COMM_RANK(active_comm,icpu,i_err)
  CALL mpi_check(i_err, 'MPI_get_cpuid')
  icpu=icpu+1 !Number starts with 1
  END SUBROUTINE MPI_get_cpuid




  SUBROUTINE MPI_IBcast(myint,leng)
  INTEGER :: leng, myint(*), i_err
  CALL tm_start(TM_MPI_BCAST)
  CALL MPI_BCAST(myint,leng,MPI_INTEGER,0,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_IBcast')
  CALL tm_stop(TM_MPI_BCAST)
  END SUBROUTINE MPI_IBcast




  SUBROUTINE MPI_RBcasts(myreal,srce)
  use kinds
  REAL(kind=dp) :: myreal
  INTEGER :: leng, i_err,srce
  leng=1
  CALL tm_start(TM_MPI_BCAST)
  CALL MPI_BCAST(myreal,leng,MPI_DOUBLE_PRECISION,srce-1,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_RBcasts')
  CALL tm_stop(TM_MPI_BCAST)
  END SUBROUTINE MPI_RBcasts




  SUBROUTINE MPI_RBcast(myreal,leng)
  use kinds
  REAL(kind=dp) :: myreal(*)
  INTEGER :: leng, i_err
  CALL tm_start(TM_MPI_BCAST)
  CALL MPI_BCAST(myreal,leng,MPI_DOUBLE_PRECISION,0,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_RBcast')
  CALL tm_stop(TM_MPI_BCAST)
  END SUBROUTINE MPI_RBcast




  SUBROUTINE MPI_Sync_Procs
  INTEGER i_err
  CALL tm_start(TM_MPI_BARRIER)
  CALL MPI_Barrier(active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_Sync_Procs')
  CALL tm_stop(TM_MPI_BARRIER)
  END SUBROUTINE MPI_Sync_Procs




  SUBROUTINE Set_IOnode(ionode)
  LOGICAL :: ionode
  INTEGER :: icpu, i_err
  ionode=.false.
  icpu=0
   CALL MPI_COMM_RANK(MPI_COMM_WORLD,icpu,i_err)
  CALL mpi_check(i_err, 'Set_IOnode')
  IF(icpu.EQ.0)ionode=.TRUE.
  END SUBROUTINE Set_IOnode



  
  SUBROUTINE MPI_GlobMaxR2s(myreal_in, comm)
  USE kinds
  REAL(kind=dp) :: myreal_in
  INTEGER, OPTIONAL, INTENT(IN) :: comm
  REAL(kind=dp) :: myreal_out
  INTEGER :: leng,i_err,use_comm
  leng=1
  use_comm = active_comm
  IF (PRESENT(comm)) use_comm = comm
  CALL tm_start(TM_MPI_ALLREDUCE)
  CALL MPI_Allreduce(myreal_in,myreal_out,leng,MPI_DOUBLE_PRECISION, &
                   MPI_MAX,use_comm,i_err)
  CALL mpi_check(i_err, 'MPI_GlobMaxR2s')
  CALL tm_stop(TM_MPI_ALLREDUCE)
   myreal_in=myreal_out
  END SUBROUTINE MPI_GlobMaxR2s
  



  SUBROUTINE MPI_GlobSumR2(myreal_in,leng)
  USE kinds
  REAL(kind=dp) :: myreal_in(*)
  INTEGER :: leng,i_err
  REAL(kind=dp), ALLOCATABLE :: myreal_out(:)
  ALLOCATE(myreal_out(leng))
  CALL tm_start(TM_MPI_ALLREDUCE)
  CALL MPI_Allreduce(myreal_in,myreal_out,leng,MPI_DOUBLE_PRECISION, &
                   MPI_SUM,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_GlobSumR2')
  CALL tm_stop(TM_MPI_ALLREDUCE)
  myreal_in(1:leng)=myreal_out(1:leng)
  DEALLOCATE(myreal_out)
  END SUBROUTINE MPI_GlobSumR2

  !==========================================================================
  ! MPI_GlobSumR2On
  !--------------------------------------------------------------------------
  ! Purpose: in-place sum of a real array on a chosen communicator.
  ! Equation: myreal <- sum over ranks of that communicator.
  ! Arguments:
  !   myreal_in(*)  intent(inout)  array, length leng
  !   leng          intent(in)     element count
  !   comm          intent(in)     MPI communicator (cp_inter_grp for k pools)
  ! Parallelisation: MPI_Allreduce MPI_SUM on comm. Ranks are not reindexed.
  ! Spec section: D6, K8.
  !==========================================================================
  SUBROUTINE MPI_GlobSumR2On(myreal_in, leng, comm)
  USE kinds
  REAL(kind=dp) :: myreal_in(*)
  INTEGER, INTENT(IN) :: leng, comm
  INTEGER :: i_err
  REAL(kind=dp), ALLOCATABLE :: myreal_out(:)
  ALLOCATE(myreal_out(leng))
  CALL tm_start(TM_MPI_ALLREDUCE)
  CALL MPI_Allreduce(myreal_in, myreal_out, leng, MPI_DOUBLE_PRECISION, &
       MPI_SUM, comm, i_err)
  CALL mpi_check(i_err, 'MPI_GlobSumR2On')
  CALL tm_stop(TM_MPI_ALLREDUCE)
  myreal_in(1:leng) = myreal_out(1:leng)
  DEALLOCATE(myreal_out)
  END SUBROUTINE MPI_GlobSumR2On
  


  SUBROUTINE MPI_GlobSumR(myreal_in,myreal_out,leng)
  USE kinds
  REAL(kind=dp) :: myreal_in(*), myreal_out(*)
  INTEGER :: leng,i_err
  CALL tm_start(TM_MPI_ALLREDUCE)
  CALL MPI_Allreduce(myreal_in,myreal_out,leng,MPI_DOUBLE_PRECISION, &
                   MPI_SUM,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_GlobSumR')
  CALL tm_stop(TM_MPI_ALLREDUCE)
  END SUBROUTINE MPI_GlobSumR




  SUBROUTINE MPI_GlobSumI(myint_in,myint_out,leng)
  INTEGER :: myint_in(*), myint_out(*)
  INTEGER :: leng,i_err
  CALL tm_start(TM_MPI_ALLREDUCE)
  CALL MPI_Allreduce(myint_in,myint_out,leng,MPI_INTEGER,MPI_SUM,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_GlobSumI')
  CALL tm_stop(TM_MPI_ALLREDUCE)
  END SUBROUTINE MPI_GlobSumI




  SUBROUTINE MPI_GlobSumI2(myint_in,leng)
  INTEGER :: myint_in(*)
  INTEGER :: leng,i_err
  INTEGER, ALLOCATABLE::  myint_out(:)
  ALLOCATE(myint_out(leng))
  CALL tm_start(TM_MPI_ALLREDUCE)
  CALL MPI_Allreduce(myint_in,myint_out,leng,MPI_INTEGER,MPI_SUM,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_GlobSumI2')
  CALL tm_stop(TM_MPI_ALLREDUCE)
  myint_in(1:leng)=myint_out(1:leng)
  DEALLOCATE(myint_out)
  END SUBROUTINE MPI_GlobSumI2




  SUBROUTINE MPI_GlobSumI2s(myint_in)
  INTEGER :: myint_in
  INTEGER :: leng,i_err
  INTEGER ::  myint_out
  leng=1
  CALL tm_start(TM_MPI_ALLREDUCE)
  CALL MPI_Allreduce(myint_in,myint_out,leng,MPI_INTEGER,MPI_SUM,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_GlobSumI2s')
  CALL tm_stop(TM_MPI_ALLREDUCE)
  myint_in=myint_out
  END SUBROUTINE MPI_GlobSumI2s


SUBROUTINE MPI_GlobSumR2s(myreal_in, comm)
  USE kinds
  REAL(kind=dp) :: myreal_in
  INTEGER, OPTIONAL, INTENT(IN) :: comm
  REAL(kind=dp) :: myreal_out
  INTEGER :: leng,i_err,use_comm
  leng=1
  use_comm = active_comm
  IF (PRESENT(comm)) use_comm = comm
  CALL tm_start(TM_MPI_ALLREDUCE)
  CALL MPI_Allreduce(myreal_in,myreal_out,leng,MPI_DOUBLE_PRECISION, &
                   MPI_SUM,use_comm,i_err)
  CALL mpi_check(i_err, 'MPI_GlobSumR2s')
  CALL tm_stop(TM_MPI_ALLREDUCE)
   myreal_in=myreal_out
  END SUBROUTINE MPI_GlobSumR2s


  SUBROUTINE MPI_GlobSumC2(mycmplx_in,leng,comm)
  complex*16 :: mycmplx_in(*)
  INTEGER :: leng,i_err
  INTEGER, OPTIONAL, INTENT(IN) :: comm
  INTEGER :: use_comm
  COMPLEX*16, ALLOCATABLE::  mycmplx_out(:)
  use_comm = active_comm
  IF (PRESENT(comm)) use_comm = comm
  ALLOCATE(mycmplx_out(leng))
  CALL tm_start(TM_MPI_ALLREDUCE)
  CALL MPI_Allreduce(mycmplx_in,mycmplx_out,leng,MPI_DOUBLE_COMPLEX,MPI_SUM,use_comm,i_err)
  CALL mpi_check(i_err, 'MPI_GlobSumC2')
  CALL tm_stop(TM_MPI_ALLREDUCE)
  mycmplx_in(1:leng)=mycmplx_out(1:leng)
  DEALLOCATE(mycmplx_out)
  END SUBROUTINE MPI_GlobSumC2


  SUBROUTINE MPI_GlobSumC(mycmplx_in,mycmplx_out,leng)
  COMPLEX*16 :: mycmplx_in(*), mycmplx_out(*)
  INTEGER :: leng,i_err
  CALL tm_start(TM_MPI_ALLREDUCE)
  CALL MPI_Allreduce(mycmplx_in,mycmplx_out,leng,MPI_DOUBLE_COMPLEX, &
                   MPI_SUM,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_GlobSumC')
  CALL tm_stop(TM_MPI_ALLREDUCE)
  END SUBROUTINE MPI_GlobSumC




  SUBROUTINE MPI_GlobSumC2s(mycmplx_in)
  COMPLEX*16 :: mycmplx_in, mycmplx_out
  INTEGER :: leng,i_err
  leng=1
  CALL tm_start(TM_MPI_ALLREDUCE)
  CALL MPI_Allreduce(mycmplx_in,mycmplx_out,leng,MPI_DOUBLE_COMPLEX, &
                   MPI_SUM,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_GlobSumC2s')
  CALL tm_stop(TM_MPI_ALLREDUCE)
  mycmplx_in=mycmplx_out
  END SUBROUTINE MPI_GlobSumC2s




  ! IP is a rank offset (send to me+IP, receive from me-IP), not a rank;
  ! MSGLEN is in bytes.
  SUBROUTINE MPI_SHIFT(MSEND,MRECV,MSGLEN,MEP,IP)
  use kinds
  INTEGER MSGLEN,MEP,IP
  REAL(kind=dp)  MSEND(*),MRECV(*)
  INTEGER status(MPI_STATUS_SIZE),IPSEND,IPRECV,&
          whoami,howmany, &
          ITYPE,IREQUEST,IERR,GID
  gid=active_comm

  call mpi_comm_rank(gid,whoami,ierr)
  CALL mpi_check(ierr, 'MPI_SHIFT (comm_rank)')
  call mpi_comm_size(gid,howmany,ierr)
  CALL mpi_check(ierr, 'MPI_SHIFT (comm_size)')

  ipsend=mod(whoami+ip+howmany,howmany)
  iprecv=mod(whoami-ip+howmany,howmany)

  itype=1
  CALL tm_start(TM_MPI_P2P)
  irequest=1
  CALL MPI_ISEND(msend,msglen,mpi_byte,ipsend,itype, &
               gid,irequest,ierr)
  CALL mpi_check(ierr, 'MPI_SHIFT (isend)')
  CALL MPI_RECV(mrecv,msglen,mpi_byte,iprecv,itype, &
               gid,status,ierr)
  CALL mpi_check(ierr, 'MPI_SHIFT (recv)')
  CALL MPI_WAIT(irequest,status,ierr)
  CALL mpi_check(ierr, 'MPI_SHIFT (wait)')
  CALL tm_stop(TM_MPI_P2P)
  END SUBROUTINE MPI_Shift




  SUBROUTINE MPI_Concat(myint_in,myint_out,leng)
  INTEGER :: myint_in(*)
  INTEGER :: leng,i_err
  INTEGER ::  myint_out(*)
  CALL tm_start(TM_MPI_ALLGATHER)
  CALL MPI_AllGather(myint_in,leng,MPI_INTEGER,myint_out,leng,MPI_INTEGER,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_Concat')
  CALL tm_stop(TM_MPI_ALLGATHER)
  END SUBROUTINE MPI_Concat




!TODO: currently, taken from CPMD. Need to re-write
  SUBROUTINE MPI_trans(OUTMSG,INMSG,LENG)
! Arguments
  COMPLEX*16 OUTMSG(*),INMSG(*)
  INTEGER :: LENG
! Variables
  INTEGER IERR,GID

  GID=active_comm
  CALL tm_start(TM_MPI_ALLTOALL)
  CALL MPI_ALLTOALL(OUTMSG,LENG,MPI_DOUBLE_COMPLEX,&
                        INMSG,LENG,MPI_DOUBLE_COMPLEX,GID,IERR)
  CALL mpi_check(IERR, 'MPI_trans (alltoall)')
  CALL tm_stop(TM_MPI_ALLTOALL)
  END SUBROUTINE MPI_trans

    SUBROUTINE MPI_SendC(sendbuf,leng,dest,tag)
  USE kinds
  COMPLEX(kind=dp) :: sendbuf(*)
  INTEGER :: leng,dest,tag,i_err
  CALL tm_start(TM_MPI_P2P)
  CALL MPI_SEND(sendbuf,leng,MPI_DOUBLE_COMPLEX,dest-1,tag,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_SendC')
  CALL tm_stop(TM_MPI_P2P)
  END SUBROUTINE MPI_SendC




  SUBROUTINE MPI_RecvC(recvbuf,leng,src,tag)
  USE kinds
  COMPLEX(kind=dp) :: recvbuf(*)
  INTEGER :: leng,src,tag,i_err
  INTEGER :: status(MPI_STATUS_SIZE)
  CALL tm_start(TM_MPI_P2P)
  CALL MPI_RECV(recvbuf,leng,MPI_DOUBLE_COMPLEX,src-1,tag,active_comm,status,i_err)
  CALL mpi_check(i_err, 'MPI_RecvC')
  CALL tm_stop(TM_MPI_P2P)
  END SUBROUTINE MPI_RecvC

  SUBROUTINE MPI_SendI(sendbuf,leng,dest,tag)
  INTEGER :: sendbuf(*)
  INTEGER :: leng,dest,tag,i_err
  CALL tm_start(TM_MPI_P2P)
  CALL MPI_SEND(sendbuf,leng,MPI_INTEGER,dest-1,tag,active_comm,i_err)
  CALL mpi_check(i_err, 'MPI_SendI')
  CALL tm_stop(TM_MPI_P2P)
  END SUBROUTINE MPI_SendI




  SUBROUTINE MPI_RecvI(recvbuf,leng,src,tag)
  INTEGER :: recvbuf(*)
  INTEGER :: leng,src,tag,i_err
  INTEGER :: status(MPI_STATUS_SIZE)
  CALL tm_start(TM_MPI_P2P)
  CALL MPI_RECV(recvbuf,leng,MPI_INTEGER,src-1,tag,active_comm,status,i_err)
  CALL mpi_check(i_err, 'MPI_RecvI')
  CALL tm_stop(TM_MPI_P2P)
  END SUBROUTINE MPI_RecvI




  !==========================================================================
  ! MPI_WorldStatsR
  !--------------------------------------------------------------------------
  ! Purpose: element-wise minimum, maximum and sum of a real array over ALL
  !   ranks of MPI_COMM_WORLD (not the CP group). Used by the timing report.
  ! Equation: xmin(i) = min_r x_r(i), xmax(i) = max_r x_r(i), xsum(i) = sum_r x_r(i).
  ! Arguments:
  !   x(n)     intent(in)   values of this rank
  !   n        intent(in)   number of values
  !   xmin(n), xmax(n), xsum(n)  intent(out)  results, identical on every rank
  ! Parallelisation: three MPI_Allreduce calls on MPI_COMM_WORLD. Not timed
  !   by the timers, so the report does not change what it measures.
  !==========================================================================
  SUBROUTINE MPI_WorldStatsR(x, n, xmin, xmax, xsum)
  USE kinds
  INTEGER, INTENT(IN) :: n
  REAL(kind=dp), INTENT(IN) :: x(n)
  REAL(kind=dp), INTENT(OUT) :: xmin(n), xmax(n), xsum(n)
  INTEGER :: i_err
  CALL MPI_Allreduce(x, xmin, n, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, i_err)
  CALL mpi_check(i_err, 'MPI_WorldStatsR (min)')
  CALL MPI_Allreduce(x, xmax, n, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, i_err)
  CALL mpi_check(i_err, 'MPI_WorldStatsR (max)')
  CALL MPI_Allreduce(x, xsum, n, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, i_err)
  CALL mpi_check(i_err, 'MPI_WorldStatsR (sum)')
  END SUBROUTINE MPI_WorldStatsR



  SUBROUTINE set_cp_groups
  USE parallel_env, ONLY: n_cp_grps, cp_grp, cp_inter_grp, cp_grp_id, cp_me, cp_ionode, ncpu, icpu, &
       global_ncpu, global_icpu, DEBUG
  INTEGER :: world_rank, world_size, grp_size, i_err
  CHARACTER(LEN=120) :: msg

  world_rank = global_icpu - 1   ! 0-based world rank
  world_size = global_ncpu

  IF (n_cp_grps < 1) n_cp_grps = 1

  IF (MOD(world_size, n_cp_grps) /= 0) THEN
    WRITE(msg,'(A,I0,A,I0,A)') 'CP_GROUPS (',n_cp_grps, &
         ') must evenly divide the number of MPI ranks (',world_size,')'
    CALL mympi_abort(trim(msg))
  ENDIF

  grp_size = world_size / n_cp_grps

  ! intra-group ("allgrp"): color = which group, key = world rank (keeps ordering)
  cp_grp_id = world_rank / grp_size
  CALL MPI_COMM_SPLIT(MPI_COMM_WORLD, cp_grp_id, world_rank, cp_grp, i_err)
  CALL mpi_check(i_err, 'set_cp_groups (split cp_grp)')
  CALL MPI_COMM_RANK(cp_grp, cp_me, i_err)
  CALL mpi_check(i_err, 'set_cp_groups (cp_grp rank)')

  ! inter-group: color = my slot within the group, so slot-0 of every group
  ! is in one inter_grp communicator, slot-1 of every group in another, etc.
  CALL MPI_COMM_SPLIT(MPI_COMM_WORLD, cp_me, world_rank, cp_inter_grp, i_err)
  CALL mpi_check(i_err, 'set_cp_groups (split cp_inter_grp)')

  cp_ionode   = (cp_me == 0)
  active_comm = cp_grp
  ncpu        = grp_size
  icpu        = cp_me + 1        ! keep AMDKIIT's existing 1-based convention
   IF (debug) WRITE(*,*) 'DEBUG: world_rank=',world_rank,' n_cp_grps=',n_cp_grps, &
             ' cp_grp_id=',cp_grp_id,' cp_me=',cp_me,' group_ncpu=',ncpu

  END SUBROUTINE set_cp_groups

END MODULE mympi
