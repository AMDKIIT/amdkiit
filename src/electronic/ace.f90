MODULE ace_module
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  USE kinds, ONLY: dp
  USE kinds, ONLY: dp
  USE cell_types, ONLY: ngpw_l
  USE electronic_state, ONLY: use_ace, status_ace, nstate, ace_dorb, switch_ace, orb, dorb, ehfx, &
       open_shell, nspin_den, n_el_up, n_el_down
  USE mympi, ONLY: MPI_GlobSumR2
  USE wfn_initialize, ONLY: gamma_overlap
  IMPLICIT NONE
  PRIVATE

  PUBLIC :: ace_valid, ace_refresh, ace_initialized
  !PUBLIC :: switch_ace, status_ace
  PUBLIC :: XI, ace_mat!, ace_dorb
  PUBLIC :: ace_initialize, ace_build, ace_apply
  PUBLIC :: ace_mark_refresh, ace_finalize

  !LOGICAL :: use_ace = .FALSE.
  LOGICAL :: ace_valid = .FALSE.
  LOGICAL :: ace_refresh = .TRUE.
  LOGICAL :: ace_initialized = .FALSE.

  ! switch_ace :: decide what to do in the HFX calculation this SCF
  !               iteration -- .FALSE. = rebuild projector (full
  !               exact-exchange calc + ace_build), .TRUE. = reuse
  !               existing projector (ace_apply only). Set every SCF
  !               iteration by the caller (wfn_opt), never by e_hfx.
  ! status_ace :: is ACE in scope for the force call happening right
  !               now. Toggled per MTS level in get_mts_forces when
  !               USE_MTS is on; defaulted TRUE once at ace_initialize
  !               for ACE-alone (non-MTS) runs.
  !LOGICAL :: switch_ace = .FALSE.
  !LOGICAL :: status_ace = .FALSE.

  ! ACE projector columns in AMDKIIT's local plane-wave representation.
  COMPLEX(dp), ALLOCATABLE :: XI(:,:)
  REAL(dp), ALLOCATABLE :: ace_mat(:,:)
  ! Per-spin Cholesky factors. Allocated only when both spin blocks are occupied.
  ! Closed shell keeps the single ace_mat(nstate,nstate) and the original BLAS order.
  REAL(dp), ALLOCATABLE :: ace_mat1(:,:)
  REAL(dp), ALLOCATABLE :: ace_mat2(:,:)
  !COMPLEX(dp), ALLOCATABLE :: ace_dorb(:,:)

  EXTERNAL :: DPOTRF, DTRTRI, ZTRMM, ZGEMM

CONTAINS

  LOGICAL FUNCTION ace_two_spin_blocks()
    ace_two_spin_blocks = open_shell .AND. nspin_den == 2 .AND. n_el_up > 0 .AND. n_el_down > 0
  END FUNCTION ace_two_spin_blocks

  SUBROUTINE ace_initialize
    IMPLICIT NONE
    INTEGER :: ierr
    IF (.NOT. use_ace) THEN
      ace_valid = .FALSE.
      ace_refresh = .TRUE.
      ace_initialized = .FALSE.
      status_ace = .FALSE.
      RETURN
    END IF
    IF (ace_initialized) RETURN
    IF (ace_two_spin_blocks()) THEN
      ALLOCATE(XI(ngpw_l,nstate), ace_mat1(n_el_up,n_el_up), ace_mat2(n_el_down,n_el_down), STAT=ierr)
    ELSE
      ALLOCATE(XI(ngpw_l,nstate), ace_mat(nstate,nstate), STAT=ierr)
    END IF

    IF (.NOT. ALLOCATED(ace_dorb)) THEN
    ALLOCATE(ace_dorb(ngpw_l,nstate))
ELSEIF (SIZE(ace_dorb,1) /= ngpw_l .OR. &
        SIZE(ace_dorb,2) /= nstate) THEN
    DEALLOCATE(ace_dorb)
    ALLOCATE(ace_dorb(ngpw_l,nstate))
ENDIF

    IF (ierr /= 0) STOP 'ACE allocation failed'
    XI = (0.0_dp,0.0_dp)
    IF (ace_two_spin_blocks()) THEN
      ace_mat1 = 0.0_dp
      ace_mat2 = 0.0_dp
    ELSE
      ace_mat = 0.0_dp
    END IF
    ace_dorb = (0.0_dp,0.0_dp)
    ace_valid = .FALSE.
    ace_refresh = .TRUE.
    ace_initialized = .TRUE.
    ! Default ACE into scope for non-MTS (ACE-alone) runs. MTS's
    ! get_mts_forces overrides this every step when USE_MTS is on.
    status_ace = .TRUE.
    switch_ace = .FALSE.   ! force a rebuild on the very first call
  END SUBROUTINE ace_initialize

  SUBROUTINE ace_build(orb,dorb_hfx)
    IMPLICIT NONE
    COMPLEX(dp), INTENT(IN) :: orb(:,:), dorb_hfx(:,:)
    COMPLEX(dp), ALLOCATABLE :: ace_chol(:,:)
    INTEGER :: info, ierr

    IF (.NOT. use_ace) RETURN
    IF (.NOT. ace_initialized) CALL ace_initialize
    IF (.NOT. ace_initialized) RETURN
  CALL tm_start(TM_ACE_BUILD)   ! timing

    IF (ace_two_spin_blocks()) THEN
      CALL ace_build_spin(1, 1, n_el_up, orb, dorb_hfx)
      CALL ace_build_spin(2, n_el_up+1, n_el_down, orb, dorb_hfx)
      ace_valid = .TRUE.
      ace_refresh = .FALSE.
  CALL tm_stop(TM_ACE_BUILD)   ! timing
      RETURN
    END IF

    XI(:,:) = dorb_hfx(:,:)

    CALL gamma_overlap(ngpw_l,nstate,nstate,ace_mat,orb,dorb_hfx)
    CALL MPI_GlobSumR2(ace_mat,nstate*nstate)

    CALL DPOTRF('L',nstate,ace_mat,nstate,info)
    IF (info /= 0) STOP 'ACE Cholesky factorization failed'
    CALL DTRTRI('L','N',nstate,ace_mat,nstate,info)
    IF (info /= 0) STOP 'ACE triangular inversion failed'

    ALLOCATE(ace_chol(nstate,nstate), STAT=ierr)
    IF (ierr /= 0) STOP 'ACE Cholesky workspace allocation failed'
    ace_chol = CMPLX(ace_mat,0.0_dp,KIND=dp)

    CALL ZTRMM('R','L','C','N',ngpw_l,nstate, &
               (1.0_dp,0.0_dp),ace_chol,nstate,XI,ngpw_l)
    DEALLOCATE(ace_chol)

    ace_valid = .TRUE.
    ace_refresh = .FALSE.
  CALL tm_stop(TM_ACE_BUILD)   ! timing
  END SUBROUTINE ace_build

  SUBROUTINE ace_apply(orb,dorb,ehfx)
    IMPLICIT NONE
    COMPLEX(dp), INTENT(IN) :: orb(:,:)
    COMPLEX(dp), INTENT(INOUT) :: dorb(:,:)
    REAL(dp), INTENT(OUT) :: ehfx
    COMPLEX(dp), ALLOCATABLE :: ace_b(:,:)
    INTEGER :: i, ierr

    ehfx = 0.0_dp
    IF (.NOT. use_ace .OR. .NOT. ace_valid) RETURN
  CALL tm_start(TM_ACE_APPLY)   ! timing

    IF (ace_two_spin_blocks()) THEN
      ace_dorb = (0.0_dp,0.0_dp)
      CALL ace_apply_spin(1, 1, n_el_up, orb, dorb, ehfx)
      CALL ace_apply_spin(2, n_el_up+1, n_el_down, orb, dorb, ehfx)
  CALL tm_stop(TM_ACE_APPLY)   ! timing
      RETURN
    END IF

    CALL gamma_overlap(ngpw_l,nstate,nstate,ace_mat,XI,orb)
    CALL MPI_GlobSumR2(ace_mat,nstate*nstate)
    ALLOCATE(ace_b(nstate,nstate), STAT=ierr)
    IF (ierr /= 0) STOP 'ACE projection workspace allocation failed'
    ace_b = CMPLX(ace_mat,0.0_dp,KIND=dp)

    ace_dorb = (0.0_dp,0.0_dp)
    CALL ZGEMM('N','N',ngpw_l,nstate,nstate, &
               (1.0_dp,0.0_dp),XI,ngpw_l,ace_b,nstate, &
               (0.0_dp,0.0_dp),ace_dorb,ngpw_l)
    dorb(:,:) = dorb(:,:) + ace_dorb(:,:)
    DEALLOCATE(ace_b)

    CALL gamma_overlap(ngpw_l,nstate,nstate,ace_mat,orb,ace_dorb)
    CALL MPI_GlobSumR2(ace_mat,nstate*nstate)
    ehfx = 0.0_dp
    DO i = 1,nstate
      ehfx = ehfx - 0.5_dp*ace_mat(i,i)
    END DO
  CALL tm_stop(TM_ACE_APPLY)   ! timing
  END SUBROUTINE ace_apply

  ! Build the ACE factor for spin block s. Columns i0:i0+ns-1 are B_s.
  ! M_s = <orb(:,B_s)|dorb_hfx(:,B_s)>, Cholesky M_s = L L^T, XI = W inv(L^T).
  ! Column blocks are copied into contiguous temporaries so gamma_overlap, which
  ! takes assumed-size arguments, is not handed an element of an assumed-shape array.
  SUBROUTINE ace_build_spin(s, i0, ns, orb, dorb_hfx)
    INTEGER, INTENT(IN) :: s, i0, ns
    COMPLEX(dp), INTENT(IN) :: orb(:,:), dorb_hfx(:,:)
    COMPLEX(dp), ALLOCATABLE :: ace_chol(:,:), cols_c(:,:), cols_w(:,:)
    INTEGER :: info, ierr

    ALLOCATE(cols_c(ngpw_l,ns), cols_w(ngpw_l,ns), STAT=ierr)
    IF (ierr /= 0) STOP 'ACE spin-block allocation failed'
    cols_c = orb(:,i0:i0+ns-1)
    cols_w = dorb_hfx(:,i0:i0+ns-1)
    IF (s == 1) THEN
      CALL gamma_overlap(ngpw_l,ns,ns,ace_mat1,cols_c,cols_w)
      CALL MPI_GlobSumR2(ace_mat1,ns*ns)
      CALL DPOTRF('L',ns,ace_mat1,ns,info)
    ELSE
      CALL gamma_overlap(ngpw_l,ns,ns,ace_mat2,cols_c,cols_w)
      CALL MPI_GlobSumR2(ace_mat2,ns*ns)
      CALL DPOTRF('L',ns,ace_mat2,ns,info)
    END IF
    IF (info /= 0) STOP 'ACE Cholesky factorization failed'
    IF (s == 1) THEN
      CALL DTRTRI('L','N',ns,ace_mat1,ns,info)
    ELSE
      CALL DTRTRI('L','N',ns,ace_mat2,ns,info)
    END IF
    IF (info /= 0) STOP 'ACE triangular inversion failed'
    ALLOCATE(ace_chol(ns,ns), STAT=ierr)
    IF (ierr /= 0) STOP 'ACE Cholesky workspace allocation failed'
    IF (s == 1) THEN
      ace_chol = CMPLX(ace_mat1,0.0_dp,KIND=dp)
    ELSE
      ace_chol = CMPLX(ace_mat2,0.0_dp,KIND=dp)
    END IF
    CALL ZTRMM('R','L','C','N',ngpw_l,ns, &
               (1.0_dp,0.0_dp),ace_chol,ns,cols_w,ngpw_l)
    XI(:,i0:i0+ns-1) = cols_w
    DEALLOCATE(ace_chol, cols_c, cols_w)
  END SUBROUTINE ace_build_spin

  ! Apply one spin block and add its exchange energy -1/2 Tr <orb|ace_dorb>.
  SUBROUTINE ace_apply_spin(s, i0, ns, orb, dorb, ehfx)
    INTEGER, INTENT(IN) :: s, i0, ns
    COMPLEX(dp), INTENT(IN) :: orb(:,:)
    COMPLEX(dp), INTENT(INOUT) :: dorb(:,:)
    REAL(dp), INTENT(INOUT) :: ehfx
    COMPLEX(dp), ALLOCATABLE :: ace_b(:,:), cols_c(:,:), cols_xi(:,:), cols_a(:,:)
    INTEGER :: i, ierr

    ALLOCATE(cols_c(ngpw_l,ns), cols_xi(ngpw_l,ns), cols_a(ngpw_l,ns), &
             ace_b(ns,ns), STAT=ierr)
    IF (ierr /= 0) STOP 'ACE projection workspace allocation failed'
    cols_c = orb(:,i0:i0+ns-1)
    cols_xi = XI(:,i0:i0+ns-1)
    IF (s == 1) THEN
      CALL gamma_overlap(ngpw_l,ns,ns,ace_mat1,cols_xi,cols_c)
      CALL MPI_GlobSumR2(ace_mat1,ns*ns)
      ace_b = CMPLX(ace_mat1,0.0_dp,KIND=dp)
    ELSE
      CALL gamma_overlap(ngpw_l,ns,ns,ace_mat2,cols_xi,cols_c)
      CALL MPI_GlobSumR2(ace_mat2,ns*ns)
      ace_b = CMPLX(ace_mat2,0.0_dp,KIND=dp)
    END IF
    CALL ZGEMM('N','N',ngpw_l,ns,ns, &
               (1.0_dp,0.0_dp),cols_xi,ngpw_l,ace_b,ns, &
               (0.0_dp,0.0_dp),cols_a,ngpw_l)
    ace_dorb(:,i0:i0+ns-1) = cols_a
    dorb(:,i0:i0+ns-1) = dorb(:,i0:i0+ns-1) + cols_a
    IF (s == 1) THEN
      CALL gamma_overlap(ngpw_l,ns,ns,ace_mat1,cols_c,cols_a)
      CALL MPI_GlobSumR2(ace_mat1,ns*ns)
      DO i = 1,ns
        ehfx = ehfx - 0.5_dp*ace_mat1(i,i)
      END DO
    ELSE
      CALL gamma_overlap(ngpw_l,ns,ns,ace_mat2,cols_c,cols_a)
      CALL MPI_GlobSumR2(ace_mat2,ns*ns)
      DO i = 1,ns
        ehfx = ehfx - 0.5_dp*ace_mat2(i,i)
      END DO
    END IF
    DEALLOCATE(ace_b, cols_c, cols_xi, cols_a)
  END SUBROUTINE ace_apply_spin

  SUBROUTINE ace_mark_refresh
    IMPLICIT NONE
    ace_valid = .FALSE.
    ace_refresh = .TRUE.
    switch_ace = .FALSE.
  END SUBROUTINE ace_mark_refresh

  SUBROUTINE ace_finalize
    IMPLICIT NONE
    IF (ALLOCATED(XI)) DEALLOCATE(XI)
    IF (ALLOCATED(ace_mat)) DEALLOCATE(ace_mat)
    IF (ALLOCATED(ace_mat1)) DEALLOCATE(ace_mat1)
    IF (ALLOCATED(ace_mat2)) DEALLOCATE(ace_mat2)
    IF (ALLOCATED(ace_dorb)) DEALLOCATE(ace_dorb)
    ace_valid = .FALSE.
    ace_refresh = .TRUE.
    ace_initialized = .FALSE.
    status_ace = .FALSE.
    switch_ace = .FALSE.
  END SUBROUTINE ace_finalize

END MODULE ace_module
