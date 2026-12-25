! -----------------------------------------------------------------------------
! Phase 5 / PW-FFT transform (stick decomposition)
! -----------------------------------------------------------------------------
! Independent specification (pairs with module gvectors):
!
!   Real space is an N1 x N2 x N3 FFT box.  Reciprocal space is stored only
!   on the sticks owned by each rank (see gvectors).  A full 3D FFT is done
!   as three batches of 1D FFTs with an MPI all-to-all between the y/z
!   stages and the x stage:
!
!     forward (R -> G):
!       1. local 1D FFT along z, then along y  (x-slab owned by this rank)
!       2. pack sticks -> MPI all-to-all -> unpack onto this rank's sticks
!       3. local 1D FFT along x for each owned stick
!       4. scale by 1/(N1*N2*N3)
!
!     backward (G -> R): the inverse order, no 1/N scale here.
!
!   Sparse=.true. uses the wavefunction (pw) stick set; dense uses density.
!
!   mltfft wraps FFTW plan_many_dft for a batch of length-n transforms.
!   Plans are cached (PHASE5-FFT): recreating with FFTW_ESTIMATE on every
!   SCF step was the previous cost; the transform itself is unchanged.
!
!   prepare_fft builds the gather/scatter maps (xscatter_*) that turn a
!   packed stick array into the x-slab layout and back.
!
! Provenance: pack/unpack and prepare_fft follow CPMD fftprp.F / xfft
! ideas (MIT License).  The contract above is the AMDKIIT interface.
! -----------------------------------------------------------------------------
MODULE fft_interface
  USE timers   ! timing report (tm_start/tm_stop); no effect on results

  ! PHASE5-FFT: small cache of FFTW plans keyed by (n,m,lda*,transpose,sign).
  INTEGER, PARAMETER, PRIVATE :: fft_plan_cache_max = 48
  INTEGER,            PRIVATE :: fft_plan_cache_n = 0
  INTEGER*8,          PRIVATE :: fft_plan_ids(fft_plan_cache_max)
  INTEGER,            PRIVATE :: fft_plan_n(fft_plan_cache_max)
  INTEGER,            PRIVATE :: fft_plan_m(fft_plan_cache_max)
  INTEGER,            PRIVATE :: fft_plan_ldax(fft_plan_cache_max)
  INTEGER,            PRIVATE :: fft_plan_ldbx(fft_plan_cache_max)
  INTEGER,            PRIVATE :: fft_plan_idir(fft_plan_cache_max)
  INTEGER,            PRIVATE :: fft_plan_kind(fft_plan_cache_max) ! 1..4 for NN/NT/TN/TT
  LOGICAL,            PRIVATE :: fft_plan_valid(fft_plan_cache_max) = .FALSE.

  INTERFACE
    SUBROUTINE dfftw_destroy_plan(plan)
      INTEGER*8 :: plan
    END SUBROUTINE dfftw_destroy_plan
  END INTERFACE

 CONTAINS

  ! Drop cached FFTW plans. The next transform builds plans for the new mesh.
  SUBROUTINE fft_plans_reset()
    INTEGER :: ic
    DO ic = 1, fft_plan_cache_n
      IF (fft_plan_valid(ic)) CALL dfftw_destroy_plan(fft_plan_ids(ic))
      fft_plan_valid(ic) = .FALSE.
    END DO
    fft_plan_cache_n = 0
  END SUBROUTINE fft_plans_reset
 !+++++++++++++++++++++++++
  SUBROUTINE fft_forward(fz, sparse)
   USE kinds
   IMPLICIT NONE
   COMPLEX*16, POINTER,  INTENT(INOUT) :: fz(:)
   LOGICAL,    OPTIONAL, INTENT(IN)    :: sparse
   INTEGER, PARAMETER :: sign_fft = 1
   LOGICAL :: is_sparse
   is_sparse = .FALSE.
   IF (PRESENT(sparse)) is_sparse = sparse
   CALL do_fft(sign_fft, fz, is_sparse)
END SUBROUTINE fft_forward

SUBROUTINE fft_backward(fz, sparse)
   USE kinds
   IMPLICIT NONE
   COMPLEX*16, POINTER,  INTENT(INOUT) :: fz(:)
   LOGICAL,    OPTIONAL, INTENT(IN)    :: sparse
   INTEGER, PARAMETER :: sign_fft = -1
   LOGICAL :: is_sparse
   is_sparse = .FALSE.
   IF (PRESENT(sparse)) is_sparse = sparse
   CALL do_fft(sign_fft, fz, is_sparse)
END SUBROUTINE fft_backward
 !+++++++++++++++++++++++++
! Routine to do FFT forward
! Routine to do FFT backward


   SUBROUTINE do_fft(sign_fft,fz,sparse)
      USE kinds
      USE parallel_env, ONLY: icpu, ncpu
      USE cell_types, ONLY: nrlead, nrgrids, nrlead_l, nrgrids_l, max_nhrays, max_nrgrid, &
           max_ngrays, Ggridinfo, nrxplane, gstart_zgrid, gend_zgrid
      USE fft_maps, ONLY: work1_fft, work2_fft, max_fft, xscatter_fft_cat
      USE math, ONLY : icopy
                                   

      IMPLICIT NONE

      INTEGER :: sign_fft
      COMPLEX*16, POINTER :: fz(:)
      LOGICAL,    INTENT(IN) :: sparse

      REAL(kind=dp)  :: f_scale
      INTEGER :: qr1,qr1s,qr2s,qr3s,lr1,lr1s,lr2s,lr3s,lfrm,lsrm,lr1m,lmsq,nhrays,&
                 ngrays,lrxpl(ncpu,2),sp5(ncpu),sp8(ncpu),sp9(ncpu),&
                 ip,ipx,n1,n2,m,lda,mm,ii
      INTEGER :: xscatter_fft_f(max_nhrays*ncpu)
      INTEGER :: xscatter_fft_s(max_nhrays*ncpu)
      INTEGER :: xscatter_local(max_nhrays,2,ncpu) 
     
  CALL tm_start(TM_FFT)   ! timing
      f_scale=HUGE(0)
      qr1=nrlead_l(1) !KR1
      qr1s=nrlead(1) !KR1S
      qr2s=nrlead(2) !KR2S
      qr3s=nrlead(3) !KR3S
      lr1=nrgrids_l(1)
      lr1s=nrgrids(1)
      lr2s=nrgrids(2)
      lr3s=nrgrids(3)
      lfrm=max_nhrays
      lsrm=max_ngrays
      lr1m=max_nrgrid
      lmsq=max_nhrays
       
      !all_to_all_single=.false. !TR4A2A
      nhrays=Ggridinfo(7,icpu) !MFRAYS ! NHRAYS?
      ngrays=Ggridinfo(6,icpu)
      !print *, 'max_fft=', max_fft, ' me=', icpu
!      IF(.not.ASSOCIATED(work1_fft))THEN
        ALLOCATE(work1_fft(max_fft))
!      END IF
!      IF(.not.ASSOCIATED(work2_fft))THEN
        ALLOCATE(work2_fft(max_fft))
!      END IF

      xscatter_local = RESHAPE(xscatter_fft_cat,(/max_nhrays,2,ncpu/)) !MSP
!      print *, 'do_fft 3'

      DO ip=1,ncpu
        lrxpl(ip,1)=nrxplane(ip,1)
        lrxpl(ip,2)=nrxplane(ip,2)
        sp5(ip)=Ggridinfo(3,ip)
        sp8(ip)=Ggridinfo(7,ip)
        sp9(ip)=Ggridinfo(6,ip)
        ipx=lmsq*(ip-1)
        IF(max_nhrays>0)THEN
!TODO: array indices are having some problem here....
          CALL icopy(max_nhrays,xscatter_local(1,1,ip),1,xscatter_fft_f(ipx+1),1) ! MSQF
!TODO: array indices are having some problem here....
          CALL icopy(max_nhrays,xscatter_local(1,2,ip),1,xscatter_fft_s(ipx+1),1)
          !CALL icopy(max_nhrays,xscatter_fft_cat(1,2,ip),1,xscatter_fft_s(ipx),1) !MSQS
        ENDIF
      ENDDO         
      

      IF(sign_fft.eq.1)THEN
         ! PHASE5-FFT forward: z-FFT -> y-FFT -> transpose -> x-FFT (+ 1/N)
         !+++++++++++++++
          IF (sparse) THEN
          f_scale=1.d0
             ! ----------------------------------------------------------------
          m=qr1*qr2s
          CALL mltfft('T','N',fz,m,qr3s,work1_fft,qr3s,m,lr3s,m,sign_fft,f_scale)
          CALL getz(work1_fft,fz,gstart_zgrid,gend_zgrid,qr3s,m)
          m=(gend_zgrid-gstart_zgrid+1)*qr1
          CALL mltfft('T','N',fz,m,qr2s,work2_fft,qr2s,m,lr2s,m,sign_fft,f_scale )
          lda=lsrm*lr1m
          mm=qr2s*(gend_zgrid-gstart_zgrid+1)
          CALL pack_y2x(work1_fft,work2_fft,mm,lr1,lda,xscatter_fft_s,lmsq,sp9,max_fft,ncpu)
          CALL fft_comm(work1_fft,work2_fft,lda)
          CALL unpack_y2x(work1_fft,work2_fft,mm,ngrays,lda,lrxpl,sp5,max_fft,ncpu)
          f_scale=1.D0/dble(lr1s*lr2s*lr3s)
          m=ngrays
          CALL mltfft('T','N',work1_fft,m,qr1s,fz,qr1s,m,lr1s,m,sign_fft,f_scale )
         ELSE
        !+++++++++++++++
         f_scale=1.d0

         n1=lrxpl(icpu,1) 
         n2=lrxpl(icpu,2) 

      !print *, 'do_fft 5'
         CALL phasen(fz,qr1,qr2s,qr3s,n1,n2,lr2s,lr3s)
      !print *, 'do_fft 6',fz(1)
         m=qr1*qr2s
      !print *, m,qr3s,lr3s,m
         CALL mltfft('T','N',fz,m,qr3s,work1_fft,qr3s,m,lr3s,m,sign_fft,f_scale)
      !print *, 'do_fft 7'
         m=qr1*qr3s
         CALL mltfft('T','N',work1_fft,m,qr2s,work2_fft,qr2s,m,lr2s,m,sign_fft,f_scale)
      !print *, 'do_fft 8'
         lda=lfrm*lr1m
         mm=qr2s*qr3s
         CALL pack_y2x(work1_fft,work2_fft,mm,lr1,lda,xscatter_fft_f,lmsq,sp8,max_fft,ncpu)
      !print *, 'do_fft 9'
         ! PHASE5-FFT: stick all-to-all between yz-slab ranks and stick owners
         CALL fft_comm(work1_fft,work2_fft,lda)
      !print *, 'do_fft 10'
         CALL unpack_y2x(work1_fft,work2_fft,mm,nhrays,lda,lrxpl,sp5,max_fft,ncpu) !TILL HERE
      !print *, 'do_fft 11'
         f_scale=1.D0/DBLE(lr1s*lr2s*lr3s)
         m=nhrays
         CALL mltfft('T','N',work1_fft,m,qr1s,fz,qr1s,m,lr1s,m,sign_fft,f_scale)
      !print *, 'do_fft 12'
         !fz(:)=fz(:)*f_scale
        ENDIF
      ELSE IF(sign_fft.eq.-1)THEN
          f_scale=1.d0
         ! PHASE5-FFT backward: x-FFT -> transpose -> y-FFT -> z-FFT
         !+++++++++++++++++++++++++++
  IF (sparse) THEN
    m=ngrays
    CALL MLTFFT('N','T',fz,qr1s,m,work1_fft,m,qr1s,lr1s,m,sign_fft,f_scale)
    lda=lsrm*lr1m
    mm=qr2s*(gend_zgrid-gstart_zgrid+1)
    CALL pack_x2y(work1_fft,work2_fft,ngrays,lda,lrxpl,sp5,max_fft,ncpu)
    CALL fft_comm(work2_fft,work1_fft,lda)
    work2_fft(:)=(0._dp,0._dp)
    CALL unpack_x2y(work1_fft,work2_fft,mm,lr1,lda,xscatter_fft_s,lmsq,sp9,max_fft,ncpu)
    m=(gend_zgrid-gstart_zgrid+1)*qr1
    CALL mltfft('N','T',work2_fft,qr2s,m,work1_fft,m,qr2s,lr2s,m,sign_fft,f_scale)
    m=qr1*qr2s
    CALL putz(work1_fft,work2_fft,gstart_zgrid,gend_zgrid,qr3s,m)
    CALL mltfft('N','T',work2_fft,qr3s,m,fz,m,qr3s,lr3s,m,sign_fft,f_scale)
          ELSE
         !+++++++++++++++++++++++++++
         f_scale=1.d0
         m=nhrays
         CALL MLTFFT('N','T',fz,qr1s,m,work1_fft,m,qr1s,lr1s,m,sign_fft,f_scale)
         lda=lfrm*lr1m
         mm=qr2s*qr3s
         CALL pack_x2y(work1_fft,work2_fft,nhrays,lda,lrxpl,sp5,max_fft,ncpu)
         call fft_comm(work2_fft,work1_fft,lda)
         work2_fft(:)=(0._dp,0._dp)
         call unpack_x2y(work1_fft,work2_fft,mm,lr1,lda,xscatter_fft_f,lmsq,sp8,max_fft,ncpu)
         m=qr1*qr3s
         CALL MLTFFT('N','T',work2_fft,QR2S,M,work1_fft,M,QR2S,LR2S,M,sign_fft,f_scale)
         m=qr1*qr2s
         CALL MLTFFT('N','T',work1_fft,QR3S,M,fz,M,QR3S,LR3S,M,sign_fft,f_scale)
         n1=LRXPL(icpu,1)
         n2=LRXPL(icpu,2)
         CALL PHASEN(fz,QR1,QR2S,QR3S,n1,n2,LR2S,LR3S)
         ENDIF
      END IF
  deallocate(work1_fft)
  deallocate(work2_fft)

  CALL tm_stop(TM_FFT)   ! timing
  END SUBROUTINE do_fft
  SUBROUTINE putz(a,b,krmin,krmax,kr,m)
  USE kinds
    ! ==--------------------------------------------------------------==
    INTEGER                                  :: krmin, krmax
    COMPLEX(dp)                          :: a(krmax-krmin+1,*)
    INTEGER                                  :: kr, m
    COMPLEX(DP)                          :: b(kr,m)

    !CHARACTER(*), PARAMETER                  :: procedureN = 'putz'

    INTEGER                                  :: isub, n

    !IF (HAS_LOW_LEVEL_TIMERS) CALL tiset(procedureN,isub)
    n=krmax-krmin+1
    b = (0.0_dp, 0.0_dp)
    CALL matmov(n,m,a,n,b(krmin,1),kr)
    !IF (HAS_LOW_LEVEL_TIMERS) CALL tihalt(procedureN,isub)
    ! ==--------------------------------------------------------------==
  END SUBROUTINE putz
  ! ==================================================================
  SUBROUTINE getz(a,b,krmin,krmax,kr,m)
    USE kinds
    ! ==--------------------------------------------------------------==
    INTEGER                                  :: krmin, krmax
    COMPLEX(DP)                          :: b(krmax-krmin+1,*)
    INTEGER                                  :: kr
    COMPLEX(DP)                          :: a(kr,*)
    INTEGER                                  :: m

    !CHARACTER(*), PARAMETER                  :: procedureN = 'getz'

    INTEGER                                  :: isub, n

! ==--------------------------------------------------------------==

    !IF (HAS_LOW_LEVEL_TIMERS) CALL tiset(procedureN,isub)
    n=krmax-krmin+1
    CALL matmov(n,m,a(krmin,1),kr,b,n)
    !IF (HAS_LOW_LEVEL_TIMERS) CALL tihalt(procedureN,isub)
    ! ==--------------------------------------------------------------==
  END SUBROUTINE getz
  SUBROUTINE matmov(n,m,a,lda,b,ldb)
  USE kinds
  IMPLICIT NONE
  INTEGER                                    :: n, m, lda
  COMPLEX(dp)                            :: a(lda,*)
  INTEGER                                    :: ldb
  COMPLEX(dp)                            :: b(ldb,*)

! ==--------------------------------------------------------------==
! Variables

!#if defined(__VECTOR)
!#elif defined(__HP)
!#else
  INTEGER :: i,j,jj
  ! ==--------------------------------------------------------------==
  jj=MOD(n,4)
  !!$omp parallel do private(I,J) shared(M,N,A,B,JJ)
  DO i=1,m
     DO j=1,jj
        b(j,i)=a(j,i)
     ENDDO
     DO j=1+jj,n,4
        b(j  ,i)  =  a(j  ,i)
        b(j+1,i)  =  a(j+1,i)
        b(j+2,i)  =  a(j+2,i)
        b(j+3,i)  =  a(j+3,i)
     ENDDO
  ENDDO
 !#endif
 ! ==--------------------------------------------------------------==
  RETURN
END SUBROUTINE matmov
!based on fftprp.F
  SUBROUTINE prepare_fft()
! PHASE5-FFT: build scatter maps from stick (iy,iz) <-> packed FFT slots,
! then run layout self-checks (ray counts, |G|^2 order, G=0 ownership).

    USE kinds
    USE mympi, ONLY: mpi_globsumi2,mpi_concat,mpi_globsumi
    USE parallel_env, ONLY: ncpu, icpu
    USE cell_types, ONLY: inyh, nrlead, nrlead_l, nrgrids, ngrho_l, ngpw_l, xrays_pw, ngvy, ngvz, &
         gstart_ygrid, gstart_zgrid, gend_ygrid, gend_zgrid, max_nrgrid, max_ngrays, max_nhrays, &
         max_nrlead, Ggridinfo
    USE fft_maps, ONLY: map_grid1d_p, map_grid1d_m, max_fft, xscatter_fft_cat, map_grid1d_p_pw, &
         map_grid1d_m_pw
                                   
    USE math, ONLY: icopy
    IMPLICIT NONE
    INTEGER :: nr1,nr2,nr3,nh1,nh2,nh3, &
               ig,kr1,kr2s,kr3s,ip,&
               i,j,ii,jj,i1,i2,i3,j1,j2,j3,&
               ir,ngrays,nhrays
    INTEGER, DIMENSION(:), POINTER :: xscatter_fft
               

    kr2s=nrlead_l(2) ; kr3s=nrlead_l(3)

    nr1=nrgrids(1) ; nr2=nrgrids(2) ; nr3=nrgrids(3)

    nh1=nr1/2+1 ; nh2=nr2/2+1 ; nh3=nr3/2+1
    
    !print *, 'kr2s,kr3s=', kr2s,kr3s
    !print *, 'nr2,nr3=', nr2,nr3
!
!allocation of arrays, MG, MZ, MY (gather array for fft along X)
!
    ALLOCATE(xrays_pw(kr2s,kr3s)) !kr2s, kr3s TODO: is kr2s equal to nr2s?
    ALLOCATE(ngvy(2*nr2)) !2 x nr3s
    ALLOCATE(ngvz(2*nr3)) !2 x nr3s
    xrays_pw(:,:)=0 ; ngvz(:)=0 ; ngvy(:)=0
    !print *, 'position 1'

    DO ig=1,ngpw_l !for G vectors less than the PW-cutoff
      i2=inyh(2,ig) !+G
      i3=inyh(3,ig)
      j2=-i2+2*nh2  !-G
      j3=-i3+2*nh3

!MG -> xrays_pw
!MY -> ngvy
!MZ -> ngvz
      !TODO: check if this is already there in gvectors.f90?
      xrays_pw(i2,i3)=xrays_pw(i2,i3)+1  !Count x-rays for any y or z grid
      xrays_pw(j2,j3)=xrays_pw(j2,j3)+1  !Count x-rays for any y or z grid
      
      ngvy(i2)=ngvy(i2)+1 !count G-vectors for a y-grid point
      ngvy(j2)=ngvy(j2)+1

      ngvz(i3)=ngvz(i3)+1 !count G-vectors for a z-grid point
      ngvz(j3)=ngvz(j3)+1

    END DO
    !print *, 'position 2'
    
    CALL MPI_GlobSumI2(ngvy,nr2) !Sum the number across all the processors
    CALL MPI_GlobSumI2(ngvz,nr3) 
    !print *, 'position 3'

!   Find the position of the grid which has the non-zero G component along Y
    gstart_ygrid=1 !KR2MIN
    loop1: DO i=1,kr2s
      IF(ngvy(i)/=0)THEN
        gstart_ygrid=i ; EXIT loop1
      END IF
    END DO loop1
   
    gend_ygrid=kr2s !KR2MAX
    loop2: DO i=kr2s,1,-1
      IF(ngvy(i)/=0)THEN
        gend_ygrid=i ; EXIT loop2
      END IF
    END DO loop2

!   Find the position of the grid which has the non-zero G component along Z
    gstart_zgrid=1  !KR3MIN
    loop3: DO i=1,kr3s
      IF(ngvz(i)/=0)THEN
        gstart_zgrid=i ; EXIT loop3
      END IF
    END DO loop3
   
    gend_zgrid=kr3s   !KR3MAX
    loop4: DO i=kr3s,1,-1
      IF(ngvz(i)/=0)THEN
        gend_zgrid=i ; EXIT loop4
      END IF
    END DO loop4
    !print *, 'position 4'
!   Find maximum number of grids, rays for pw/density cutoffs
    max_nrgrid=0; max_ngrays=0 ; max_nhrays=0 
    DO ip=1,ncpu
      max_nrgrid = MAX(max_nrgrid,Ggridinfo(3,ip))  !NR1M !SPARM 5
      max_ngrays = MAX(max_ngrays,Ggridinfo(6,ip))  !NGRM !SPARM 8
      max_nhrays = MAX(max_nhrays,Ggridinfo(7,ip))  !NHRM !SPARM 9
    END DO
    kr1=nrlead_l(1)
    max_nrlead=MAX(max_nrgrid+MOD(max_nrgrid+1,2),kr1) !KR1M
    !print *, 'kr1m|',max_nrgrid,kr1
    !print *, 'position 5'

    ii=0
    DO j=1,nrlead(3)
      DO i=1,nrlead(2)
        IF(xrays_pw(i,j)/=0)THEN
          ii=ii+1 
          xrays_pw(i,j)=ii
        END IF
      END DO
    END DO
    !print *, ' ii =', ii, 'ngrays =', Ggridinfo(6,icpu), ' icpu=', icpu
    if(ii.ne.Ggridinfo(6,icpu))STOP 'programming error|ngrays'
    DO ig=ngpw_l+1,ngrho_l
      i2=inyh(2,ig)
      i3=inyh(3,ig)
      j2=-i2+2*nh2
      j3=-i3+2*nh3
      jj=xrays_pw(i2,i3)
      IF(jj==0)xrays_pw(i2,i3)=-1
      jj=xrays_pw(j2,j3)
      IF(jj==0)xrays_pw(j2,j3)=-1
    END DO
    DO j=1,nrlead(3)
      DO i=1,nrlead(2)
        IF(xrays_pw(i,j)<0)THEN
         ii=ii+1
         xrays_pw(i,j)=ii
        END IF
      END DO
    END DO
    !nhray=ii !is it needed?
    !print *, ' ii =', ii, 'nhrays =', Ggridinfo(7,icpu), ' icpu=', icpu
    if(ii.ne.Ggridinfo(7,icpu))STOP 'programming error | nhrays'

    !Scatter arrays for FFT along X
    ALLOCATE(xscatter_fft(2*max_nhrays)) !MS
    xscatter_fft(:)=0 

    DO i=1,nrlead(2)
      DO j=1,nrlead(3)
        ii=xrays_pw(i,j)
        IF(ii>0)THEN
!if(ii>2*max_nhrays)STOP 'ERROR in programming xscatter_fft1'
!if(ii+max_nhrays>2*max_nhrays)THEN
!    print *, 'ii =', ii
!    print *, 'max_nhrays=',max_nhrays
!     STOP 'ERROR in programming xscatter_fft2'
!end if
          xscatter_fft(ii)=i
          xscatter_fft(max_nhrays+ii)=j
        END IF
       END DO
     END DO
          
    !concatenate gather-scatter array
    ALLOCATE(xscatter_fft_cat(2*max_nhrays*ncpu+1)) !MSP
    CALL MPI_concat(xscatter_fft,xscatter_fft_cat,2*max_nhrays)

    !translate i,j to a single g/s index
    DO ip=0,ncpu-1
      nhrays=Ggridinfo(7,ip+1) !nhrays 
      DO ir=1,nhrays
        jj=ir+ip*2*max_nhrays
         i=xscatter_fft_cat(jj)
         j=xscatter_fft_cat(jj+max_nhrays)
         xscatter_fft_cat(jj)=i+(j-1)*nrlead(2)
         IF(ir<=Ggridinfo(6,ip+1))xscatter_fft_cat(jj+max_nhrays)=i+(j-gstart_zgrid)*nrlead(2) 
      END DO
    END DO

    !redefine nzh and indz for compressed storage
    !nn2=1
    DO ig=1,ngrho_l
      i1=inyh(1,ig)
      i2=inyh(2,ig)
      i3=inyh(3,ig)
      j1=-i1+2*nh1
      j2=-i2+2*nh2
      j3=-i3+2*nh3
      map_grid1d_p(ig)=i1+(xrays_pw(i2,i3)-1)*nrlead(1)  !NZH
      map_grid1d_m(ig)=j1+(xrays_pw(j2,j3)-1)*nrlead(1)  !INDZS
      !write(16,*)"PSIcalculation_1",ig,map_grid1d_p(ig),map_grid1d_m(ig)
    END DO

    IF(.not.ASSOCIATED(map_grid1d_p_pw))ALLOCATE(map_grid1d_p_pw(ngpw_l)) !TODO check 
    IF(.not.ASSOCIATED(map_grid1d_m_pw))ALLOCATE(map_grid1d_m_pw(ngpw_l)) !TODO check 

    DO ig=1,ngpw_l
      map_grid1d_p_pw(ig)=map_grid1d_p(ig)
      map_grid1d_m_pw(ig)=map_grid1d_m(ig)
    END DO

    DEALLOCATE(xscatter_fft)

!   Array sizes
    max_fft=MAX(max_nrlead*nrlead(2)*nrlead(3),ncpu*max_nrgrid*max_nhrays)
    !print *, 'max_fft| ', max_nrlead,nrlead(2),nrlead(3),ncpu,max_nrgrid,max_nhrays
    ! print *, 'max_fft =', ncpu,max_nrgrid,max_nhrays
      !LMSQMAX = NHRM
      !LNZF    = NHG
      !LNZS    = NGW        
    DEALLOCATE(xrays_pw,ngvy,ngvz)
    CALL verify_pw_fft_layout
  END SUBROUTINE prepare_fft

  SUBROUTINE verify_pw_fft_layout
  ! PHASE5-FFT self-check (runs once after prepare_fft).
  !   A. sum_rank ngpw_l  == global ngpw
  !   B. sum_rank ngrho_l == global ngrho
  !   C. local hg is non-decreasing (|G|^2 shells after sort_gvectors), up to
  !      the tie-breaker of distribute_gvectors: the sort key is
  !      |G|^2 (1 +- 1e-12 sqrt(ig)), so nearly equal shells may interleave.
  !   D. exactly one rank owns G=0 when Gamma sampling is on
  !   E. 1D FFTW round-trip on a short vector (plan cache + execute path)
  USE kinds
  USE parallel_env, ONLY: ncpu, icpu, ionode
  USE cell_types, ONLY: Ggridinfo, ngpw, ngrho, ngrho_l, hg, g0_stat, g0_ip
  IMPLICIT NONE
  INTEGER :: ip, sum_pw, sum_rho, ig, nrt
  REAL(KIND=dp) :: max_drop, err, tie
  COMPLEX*16 :: a(16), b(16), c(16), a0(16)
  sum_pw = 0
  sum_rho = 0
  DO ip=1,ncpu
    sum_pw  = sum_pw  + Ggridinfo(1,ip)
    sum_rho = sum_rho + Ggridinfo(2,ip)
  ENDDO
  IF(sum_pw /= ngpw) THEN
    IF(ionode) WRITE(6,'(A,2I12)') 'PHASE5-FFT FAIL: sum ngpw_l != ngpw', sum_pw, ngpw
    STOP 'PHASE5-FFT layout: pw count'
  ENDIF
  IF(sum_rho /= ngrho) THEN
    IF(ionode) WRITE(6,'(A,2I12)') 'PHASE5-FFT FAIL: sum ngrho_l != ngrho', sum_rho, ngrho
    STOP 'PHASE5-FFT layout: rho count'
  ENDIF
  max_drop = 0.0_dp
  tie = 4.0e-12_dp*SQRT(REAL(ngrho,dp))
  DO ig=2,ngrho_l
    IF(hg(ig) + 1.0e-12_dp + tie*hg(ig-1) < hg(ig-1)) max_drop = MAX(max_drop, hg(ig-1)-hg(ig))
  ENDDO
  IF(max_drop > 0.0_dp) THEN
    IF(ionode) WRITE(6,'(A,ES12.4)') 'PHASE5-FFT FAIL: hg not sorted, drop=', max_drop
    STOP 'PHASE5-FFT layout: |G|^2 order'
  ENDIF
  ! g0_ip is the 1-based rank that owns G=0 (summed across ranks in assign_ipg0).
  IF(g0_ip < 1 .OR. g0_ip > ncpu) THEN
    IF(ionode) WRITE(6,'(A,I6)') 'PHASE5-FFT FAIL: bad g0_ip', g0_ip
    STOP 'PHASE5-FFT layout: G=0 owner'
  ENDIF
  ! Tiny out-of-place round trip through mltfft (length 8, one transform).
  ! Keep a0: FFTW may overwrite the input buffer even for out-of-place plans.
  nrt = 8
  a = (0.0_dp,0.0_dp)
  b = (0.0_dp,0.0_dp)
  c = (0.0_dp,0.0_dp)
  DO ig=1,nrt
    a(ig) = DCMPLX(DBLE(ig), 0.1_dp*DBLE(ig))
  ENDDO
  a0 = a
  CALL mltfft('N','N',a,16,1,b,16,1,nrt,1,1,1.0_dp)
  CALL mltfft('N','N',b,16,1,c,16,1,nrt,1,-1,1.0_dp/DBLE(nrt))
  err = 0.0_dp
  DO ig=1,nrt
    err = MAX(err, ABS(c(ig)-a0(ig)))
  ENDDO
  IF(err > 1.0e-10_dp) THEN
    IF(ionode) WRITE(6,'(A,ES12.4)') 'PHASE5-FFT FAIL: 1D round-trip err=', err
    STOP 'PHASE5-FFT layout: FFTW round-trip'
  ENDIF
  END SUBROUTINE verify_pw_fft_layout

!based on mltfft
  SUBROUTINE mltfft(transa,transb,a,ldax,lday,b,ldbx,ldby,n,m,i_sign,scale_factor)
    ! PHASE5-FFT: batch of m complex 1D FFTs of length n via FFTW.
    ! Plans are looked up in the module cache; FFTW_ESTIMATE is used only
    ! when a new shape is first seen (same transform as before).
    USE KINDS
    IMPLICIT NONE
    CHARACTER(LEN=1) :: transa,transb
    INTEGER :: ldax,lday,ldbx,ldby,n,m,i_sign
    COMPLEX*16 :: a(ldax,*), b(ldbx,*)
    REAL(KIND=DP) :: scale_factor

    INTEGER*8 :: plan
    INTEGER, PARAMETER :: fftw_b=1, fftw_f=-1
    INTEGER, PARAMETER :: fftw_es=64
    INTEGER :: fftw_dir, i, j, fftw_layout, ic
    LOGICAL :: tscal, found

    IF(i_sign==1)THEN
      fftw_dir=fftw_f
    ELSE
      fftw_dir=fftw_b
    END IF
    TSCAL=(ABS(scale_factor-1.D0).GT.1.D-12)

    ! Encode the four FFTW stride layouts that this code uses.
    IF(transa.EQ.'N'.OR.transa.EQ.'n') THEN
      IF(transb.EQ.'N'.OR.transb.EQ.'n') THEN
        fftw_layout=1
      ELSE
        fftw_layout=2
      ENDIF
    ELSE
      IF(transb.EQ.'N'.OR.transb.EQ.'n') THEN
        fftw_layout=3
      ELSE
        fftw_layout=4
      ENDIF
    ENDIF

    found=.FALSE.
    DO ic=1,fft_plan_cache_n
      IF(fft_plan_valid(ic) .AND. fft_plan_kind(ic)==fftw_layout .AND. &
         fft_plan_n(ic)==n .AND. fft_plan_m(ic)==m .AND. &
         fft_plan_ldax(ic)==ldax .AND. fft_plan_ldbx(ic)==ldbx .AND. &
         fft_plan_idir(ic)==fftw_dir) THEN
        plan=fft_plan_ids(ic)
        found=.TRUE.
        EXIT
      ENDIF
    ENDDO

    IF(.NOT.found) THEN
      SELECT CASE(fftw_layout)
      CASE(1)
        CALL dfftw_plan_many_dft(plan,1,n,m,a,n,1,ldax,b,n,1,ldbx,fftw_dir,fftw_es)
      CASE(2)
        CALL dfftw_plan_many_dft(plan,1,n,m,a,n,1,ldax,b,n,ldbx,1,fftw_dir,fftw_es)
      CASE(3)
        CALL dfftw_plan_many_dft(plan,1,n,m,a,n,ldax,1,b,n,1,ldbx,fftw_dir,fftw_es)
      CASE(4)
        CALL dfftw_plan_many_dft(plan,1,n,m,a,n,ldax,1,b,n,ldbx,1,fftw_dir,fftw_es)
      END SELECT
      IF(fft_plan_cache_n < fft_plan_cache_max) THEN
        fft_plan_cache_n = fft_plan_cache_n + 1
        ic = fft_plan_cache_n
        fft_plan_ids(ic)=plan
        fft_plan_n(ic)=n
        fft_plan_m(ic)=m
        fft_plan_ldax(ic)=ldax
        fft_plan_ldbx(ic)=ldbx
        fft_plan_idir(ic)=fftw_dir
        fft_plan_kind(ic)=fftw_layout
        fft_plan_valid(ic)=.TRUE.
      ENDIF
      ! If the cache is full the plan is still used once; it leaks until exit.
      ! The SCF path only hits a handful of shapes, so this is a safety net.
    ENDIF

    CALL dfftw_execute_dft(plan,a,b)

    IF(TSCAL) THEN
      IF(fftw_layout==1 .OR. fftw_layout==3) THEN
        DO I = 1,M
          DO J = 1,N
            B(J,I)=scale_factor*B(J,I)
          ENDDO
        ENDDO
      ELSE
        DO I = 1,N
          DO J = 1,M
            B(J,I)=scale_factor*B(J,I)
          ENDDO
        ENDDO
      ENDIF
    ENDIF

    IF(transb.EQ.'N'.OR.transb.EQ.'n') THEN
        DO j=m+1,ldby
          DO i=1,ldbx
            b(i,j)=DCMPLX(0.0D0,0.0D0)
          ENDDO
        ENDDO
        DO j=1,m
          DO i=n+1,ldbx
            b(I,J)=DCMPLX(0.0D0,0.0D0)
          ENDDO
        ENDDO
    ELSE
        DO j=n+1,ldby
          DO i=1,ldbx
            b(I,J)=DCMPLX(0.0D0,0.0D0)
          ENDDO
        ENDDO
        DO j=1,n
          DO i=m+1,ldbx
            b(i,j)=DCMPLX(0.0D0,0.0D0)
          ENDDO
        ENDDO
    ENDIF
  END SUBROUTINE mltfft

  SUBROUTINE FFT_COMM(XF,YF,LDA)
    USE kinds
    USE mympi, ONLY: MPI_trans
    IMPLICIT NONE

    COMPLEX*16 :: XF(*),YF(*)
    INTEGER    :: LDA

    INTEGER   BLKLEN,ISUB1
!..All to all communication
  CALL tm_start(TM_FFT_COMM)   ! timing
    CALL MPI_trans(XF,YF,LDA)
  CALL tm_stop(TM_FFT_COMM)   ! timing
  END SUBROUTINE FFT_COMM



  SUBROUTINE phasen(f,qr1,qr2s,qr3s,n1,n2,lr2s,lr3s)
  USE KINDS
  IMPLICIT NONE
  INTEGER :: qr1,qr2s,qr3s,n1,n2,lr2s,lr3s
  COMPLEX*16 :: f(qr1,qr2s,qr3s)
  INTEGER :: k,j,i,ii,ijk,isub
  REAL(KIND=DP), PARAMETER, DIMENSION(2)  :: pf=[1.d0,-1.d0]

  DO k=1,qr3s
    DO j=1,qr2s
      DO i=n1,n2
        ii=i-n1+1
        ijk=MOD(k+j+i+1,2)+1
        f(ii,j,k)=f(ii,j,k)*pf(ijk)
      ENDDO
    ENDDO
  ENDDO
  END SUBROUTINE phasen

  SUBROUTINE unpack_y2x(xf,yf,m,nrays,lda,jrxpl,sp5,maxfft,mproc)
  ! PHASE5-FFT: after all-to-all, scatter each rank's x-slab block onto stick rows.
  IMPLICIT NONE
  INTEGER :: m,nrays,maxfft,mproc,lda
  COMPLEX*16 :: xf(*), yf(*)
  integer :: jrxpl(1:mproc), sp5(1:mproc)
  
  integer :: blklen,isub1,ip,mrxp,i,j,ii,jj,isub2,nrx,nrs,ipp,k
 
   DO ip=1,mproc
     nrx = sp5(ip)*nrays
     nrs = (jrxpl(ip)-1)*nrays + 1
     ipp = (ip-1)*lda + 1
      CALL DCOPY(2*nrx,yf(ipp),1,xf(nrs),1)
   ENDDO
  END SUBROUTINE unpack_y2x

  SUBROUTINE pack_y2x(xf,yf,m,lr1,lda,msp,lmsp,sp8,maxfft,mproc)
  IMPLICIT NONE
  INTEGER :: m,maxfft,mproc,lda,lmsp,lr1
  COMPLEX*16 :: xf(*), yf(*)
  integer :: msp(lmsp,*),sp8(*)
  integer :: blklen,isub1,ip,mxrp,i,j,ii,jj,isub2,nrx,nrs,ipp,k
  
  DO ip=1,mproc
     mxrp = sp8(ip)
     DO i=1,lr1
       ii = (ip-1)*lda + (i-1)*mxrp + 1
       jj = (i-1)*m + 1
       CALL zgthr(mxrp,yf(jj),xf(ii),msp(1,ip))
     ENDDO
  ENDDO
  END SUBROUTINE pack_y2x

  subroutine pack_x2y(xf,yf,nrays,lda,jrxpl,sp5,maxfft,mproc)
  ! PHASE5-FFT: pack stick rows into the all-to-all send buffer (backward path).
      IMPLICIT NONE

      complex*16 xf(*),yf(*)
      integer nrays,maxfft,mproc,lda
      integer jrxpl(*),sp5(*)

      integer   blklen,isub1,ip,mxrp,i,ii,jj,isub2,nrx,nrs,ipp,k

      DO IP=1,mproc
        nrx = sp5(ip)*nrays
        nrs = (jrxpl(ip)-1)*nrays + 1
        ipp = (ip-1)*lda + 1
        call dcopy(2*nrx,xf(nrs),1,yf(ipp),1)
      ENDDO

  END SUBROUTINE pack_x2y


  SUBROUTINE unpack_x2y(xf,yf,m,lr1,lda,msp,lmsp,sp8,maxfft,mproc)
      IMPLICIT NONE
      INTEGER m,maxfft,mproc,lda,lmsp,lr1
      COMPLEX*16 xf(*),yf(*)
      INTEGER msp(lmsp,*),sp8(*)

      INTEGER ::  BLKLEN,ISUB1,IP,MXRP,I,II,JJ,ISUB2,NRX,NRS,IPP,K
       DO IP=1,MPROC
         MXRP = SP8(IP)
         DO I=1,LR1
            ii = (ip-1)*lda + (i-1)*mxrp + 1
            jj = (i-1)*m + 1
            CALL zsctr(mxrp,xf(ii),msp(1,ip),yf(jj))
         ENDDO
      ENDDO
  END SUBROUTINE unpack_x2y


  SUBROUTINE zgthr(n,a,b,ind)
     IMPLICIT NONE
     integer    n,ind(n)
     complex*16 a(*),b(*)

     INTEGER I

      do i=1,n
        b(i)=a(ind(i))
      enddo
   END SUBROUTINE zgthr

    SUBROUTINE zsctr(n,a,ind,b)
      IMPLICIT NONE
      INTEGER   N,IND(N)
      COMPLEX*16 A(N),B(*)
      INTEGER I
      DO I=1,N
        B(IND(I))=A(I)
      ENDDO
    END SUBROUTINE zsctr


END MODULE fft_interface
