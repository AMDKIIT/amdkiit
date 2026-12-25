! -----------------------------------------------------------------------------
! Origin: adapted from CPMD (https://github.com/CPMD-code), MIT License.
! Energy terms follow CPMD; the HFX CP-group distribution mirrors CPMD
! cp_inter_me / cp_nogrp semantics. The HFX/ACE implementation is AMDKIIT's.
! -----------------------------------------------------------------------------
MODULE total_energy
  USE timers   ! timing report (tm_start/tm_stop); no effect on results
  use kinds
  IMPLICIT NONE
  INTEGER(KIND=8),PRIVATE :: nbr_rwfn_precomputed = 0  
  INTEGER(KIND=8),PRIVATE :: nbr_integrals = 0
 
  COMPLEX(dp), ALLOCATABLE, PRIVATE, SAVE :: hfx_scgx(:)
  LOGICAL,                  SAVE :: hfx_kernel_ready = .FALSE.
  ! X(G) of E_x = sum_G v(G) X(G), before the cell_volume factor. Filled only
  ! while want_stress is true. Half sphere: G /= 0 already holds both hemispheres.
  REAL(dp), ALLOCATABLE, SAVE :: hfx_xgamma(:)
  INTEGER, PARAMETER :: hfx_dist_block_cyclic = 1
  INTEGER, PARAMETER :: hfx_dist_dynamic      = 2
 
  INTEGER,DIMENSION(:,:),ALLOCATABLE,PRIVATE :: tick_blks
 
  TYPE :: iterator_t
    INTEGER :: blk_count,max_blk_count
    INTEGER,DIMENSION(:),POINTER :: dist => NULL()
  END TYPE iterator_t
 
  TYPE :: dist_t
     INTEGER :: TYPE,nblks_loc,nblks
     INTEGER,DIMENSION(:),POINTER :: dist => NULL()
  END TYPE dist_t
  TYPE, PUBLIC :: heap_t
     INTEGER :: n = 0
     INTEGER,DIMENSION(:),ALLOCATABLE :: vals
     INTEGER,DIMENSION(:),ALLOCATABLE :: keys
  END TYPE heap_t
 
  TYPE :: thresh_t
     INTEGER :: int_local_count=0
     ! decide if the integrals need to be recomputed
     LOGICAL :: init_ints
     ! local data, allocated with thresh_init/clean_local
     INTEGER,DIMENSION(:),ALLOCATABLE :: new_vals!, bin_vals
     REAL(dp),DIMENSION(:),ALLOCATABLE :: acc_vals!, max_vals
 
     ! global data, should be allocated outside
     REAL(dp),DIMENSION(:),ALLOCATABLE :: int_vals
  END TYPE thresh_t
 
 
  TYPE(thresh_t), PRIVATE, SAVE :: thresh
  
  TYPE :: pp_t
     ! pair of pairs type
     !
     ! nbr of pair of pairs
     INTEGER :: n_pp=0
     !
     !
     INTEGER :: r_offset, c_offset
     !
     ! ptr to the pairs
     INTEGER, ALLOCATABLE, DIMENSION(:) :: pp_ptr
     !
     ! the pair of pairs ( ((r1,c1)), ((r2,c1),(r4,c1)), ... )
     INTEGER, ALLOCATABLE, DIMENSION(:,:) :: pp
  END TYPE pp_t
 
  TYPE :: list_t
     !
     ! nbr entries in the list
     INTEGER :: n=0
     !
     ! list of absolute positions
     INTEGER, ALLOCATABLE, DIMENSION(:) :: a
     !
     ! list of relative positions
     INTEGER, ALLOCATABLE, DIMENSION(:) :: r
     !
     ! where entries are stored (>0 : real, <0 : complex)
     ! the size is at most max_block_size
     INTEGER, ALLOCATABLE, DIMENSION(:) :: stored_in
  END TYPE list_t
 
  !PUBLIC :: build_dist
 
  CONTAINS
 
  SUBROUTINE e_total
  USE kinds
  USE parallel_env, ONLY: IONODE, DEBUG
  USE cell_types, ONLY: cell_volume
  USE electronic_state, ONLY: estat, eh, esr, eself, etotal, enl, eloc, eke, exc, hfx_scale, ehfx
  USE constants
  USE mympi
 
  IMPLICIT NONE
  INTEGER i,is,ig,isa
  COMPLEX(KIND=dp) :: tmp
   
  CALL tm_start(TM_E_TOTAL)   ! timing
  CALL e_hartree
  CALL e_sr
  estat= (REAL(eh)*cell_volume) + esr-eself!/DBLE(ncpu)!nproc)
  CALL e_ke
  CALL e_xc   
! if(icpu==1)then
  etotal=enl+eloc+eke+exc+estat
 
  IF (hfx_scale > 0.0_dp) THEN
    CALL e_hfx 
    exc    = exc    + ehfx
    etotal = etotal + ehfx 
  ELSE
    ehfx = 0.0_dp
  ENDIF
 
 
 
if(IONODE.AND.DEBUG)then
OPEN(7,FILE="energy.dat",STATUS="unknown",position="APPEND")
  WRITE(*,'(1A,A30,A2,T38,F15.10,A5)'),"#",'TOTAL ENERGY',"=",etotal,"A.U."!ehatree
  WRITE(*,'(1A,A30,A2,T38,F15.10,A5)')"#",'KINETIC ENERGY',"=",eke,"A.U."
  WRITE(*,'(1A,A30,A2,T38,F15.10,A5)')"#",'ELECTROSTATIC ENERGY',"=",estat,"A.U."
  WRITE(*,'(1A,A30,A2,T38,F15.10,A5)'),"#",'SELF ENERGY CONTRIBUTION',"=",dreal(eself),"A.U."
  WRITE(*,'(1A,A30,A2,T38,F15.10,A5)'),"#",'OVERLAP ENERGY CONTRIBUTION',"=",esr,"A.U."
  WRITE(*,'(1A,A30,A2,T38,F15.10,A5)')"#",'LOCAL PP ENERGY',"=",dreal(eloc),"A.U."
  WRITE(*,'(1A,A30,A2,T38,F15.10,A5)')"#",'NON LOCAL PP ENERGY',"=",enl,"A.U."
  WRITE(*,'(1A,A30,A2,T38,F15.10,A5)')"#",'EXCHANGE CORRELATION ENERGY',"=",exc-ehfx,"A.U."
  WRITE(7,*) "********"
 CLOSE(7)
endif
   
  CALL tm_stop(TM_E_TOTAL)   ! timing
  ENd SUBROUTINE
 
  SUBROUTINE e_ke
  USE kinds
  USE cell_types, ONLY: ngpw_l, hg, twopibya2
  USE electronic_state, ONLY: eke, nstate, orb, occ
  USE constants
  use mympi
  IMPLICIT NONE
  INTEGER i,is,ig,isa
  REAL(kind=dp) :: ekin
  COMPLEX*16 :: tmp
 
  CALL tm_start(TM_E_KE)   ! timing
  eke=0._dp
  DO i=1,nstate
     ekin=0._dp
    DO ig=1,ngpw_l
      tmp=orb(ig,i)
      ekin=ekin+hg(ig)*REAL(CONJG(tmp)*tmp)
    END DO
    
    eke=eke+ekin*occ(i)
  END DO
  eke=eke*twopibya2
  CALL MPI_GlobSumR2s(EKE)
  CALL tm_stop(TM_E_KE)   ! timing
  END SUBROUTINE
 
 
  SUBROUTINE e_hartree
  USE kinds
  USE cell_types, ONLY: g0_stat, ngrho_l, twopibya2, hg, symmetry, cell_volume
  USE electronic_state, ONLY: rho_g, eh, eion, ee, elpp, eself, charge, open_shell, nspin_den
  USE ions_types, ONLY: eigrxrhos, eigrxvps, sp_t, atom_p_sp, zv, raggio
  USE constants
  USE fft_interface
  USE MYMPI
  IMPLICIT NONE
  INTEGER is,ig,ig1
  COMPLEX*16 rhog
  COMPLEX(KIND=dp), DIMENSION(:), POINTER :: work
 
  CALL tm_start(TM_E_HARTREE)   ! timing
  if(g0_stat) then
    ig1=2
    rhog=rho_g(1,1)+eigrxrhos(1)
    eh=(0.0d0,0.0d0)!
    eion=(0.0d0,0.0d0)!
    ee=(0.0d0,0.0d0)! 
    elpp=0.5d0*eigrxvps(1)*CONJG(rho_g(1,1))
  else
    ig1=1
    eh=(0.0d0,0.0d0)
    eion=(0.0d0,0.0d0)
    ee=(0.0d0,0.0d0)
    elpp=(0.0d0,0.0d0)
  endif
  !print*,(DCMPLX(fourpi/(twopibya2*hg(ig)),0.D0)),rhog(1,1)
  do ig=ig1,ngrho_l
    rhog=rho_g(ig,1)+eigrxrhos(ig)
    eh=eh+((DCMPLX(fourpi/(twopibya2*hg(ig)),0.D0))*rhog)*conjg(rhog)
    eion=eion+(DCMPLX(fourpi/(twopibya2*hg(ig)),0.D0))*eigrxrhos(ig)*conjg(eigrxrhos(ig))
    ee=ee+(DCMPLX(fourpi/(twopibya2*hg(ig)),0.D0))*rho_g(ig,1)*CONJG(rho_g(ig,1)) 
    elpp=elpp+eigrxvps(ig)*CONJG(rho_g(ig,1)) 
  enddo
  !
 
  CALL MPI_GlobSumC2s(elpp)
  CALL MPI_GlobSumC2s(eh)
 
  eself=0.d0
  do is=1,sp_t
    eself=eself+dble(atom_p_sp(is))*zv(is)*zv(is)/raggio
  enddo
    eself=eself/sqrt(2.d0*pi)
 
 ! Correction for charged systems
  if(symmetry.NE.0) then
    do is=1,sp_t
      eself=eself+(charge*pi/cell_volume)*dble(atom_p_sp(is))*zv(is)*raggio**2
    enddo
  endif
!  endif
    !e_hat= (DREAL(eh)*cell_volume) + esr+eself/DBLE(ncpu)!nproc)
    if(open_shell.and.nspin_den.eq.2)then
       do ig=1,ngrho_l
          !rho_g(ig,1)=rho_g(ig,1)-rho_g(ig,2)
       enddo
     endif
  CALL tm_stop(TM_E_HARTREE)   ! timing
  END SUBROUTINE
  
  SUBROUTINE e_sr
  USE kinds
  USE parallel_env, ONLY: icpu
  USE run_control, ONLY: TFOR
  USE cell_types, ONLY: a_lattice, symmetry, nlp, a_cell
  USE electronic_state, ONLY: esr
  USE ions_types, ONLY: force, NA_MAX, sp_t, zv, raggio, atom_p_sp, IATPE, atco
  USE constants
  USE mympi
  IMPLICIT NONE
  REAL(KIND=dp)    ARGMAX          !DERFC(ARG) and DEXP(-ARG*ARG) underflow
  PARAMETER (ARGMAX=20.D0)
  REAL(KIND=dp)  RXLM1,RXLM2,RXLM3,ZV2,RCKJ,YLM,ZLM,ERRE2,RLM,ARG,ESRTZERO,ADDESR,ADDPRE,&
  &        REPAND,XLM,xlm_p,ylm_p,zlm_p
  REAL(KIND=dp)  TFION1,TFION2,TFION3,TFION4,TFION5,TFION6
  INTEGER ISUB,K,J,L,M,LAX,INF,IX,IY,IZ,ISHFT,IAT
  LOGICAL TZERO
  CALL tm_start(TM_E_SR)   ! timing
  IF(.NOT.ASSOCIATED(force)) ALLOCATE(force(3,NA_MAX,sp_t))
  force=0._dp
  esr=0._dp
  iat=0
  DO k=1,sp_t
    DO j=k,sp_t
      zv2=zv(k)*zv(j)
      IF(ABS(zv2).lt.1.d-10) GOTO 2000
      rckj=SQRT(raggio*raggio+raggio*raggio)
      lax=atom_p_sp(k)
        DO l=1,lax
         IF(IATPE(IAT+L).NE.icpu) GOTO 1000
          inf=1
          IF(k.eq.j)inf=l
            DO m=inf,atom_p_sp(j)
 
              IF(l.eq.m.and.k.eq.j) THEN
                xlm=0.d0
                ylm=0.d0
                zlm=0.d0
                tzero=.true.
              ELSE
                tzero=.false.
                xlm_p=atco(1,l,k)-atco(1,m,j)
                ylm_p=atco(2,l,k)-atco(2,m,j)
                zlm_p=atco(3,l,k)-atco(3,m,j)
                CALL apply_pbc(xlm_p,ylm_p,zlm_p,xlm,ylm,zlm,1,a_lattice,symmetry) 
              ENDIF
              IF(TFOR) THEN
                TFION1 = force(1,L,K)
                TFION2 = force(2,L,K)
                TFION3 = force(3,L,K)
                TFION4 = force(1,M,J)
                TFION5 = force(2,M,J)
                TFION6 = force(3,M,J)
              ENDIF
              DO ix=-nlp,nlp
                DO iy=-nlp,nlp
                  DO iz=-nlp,nlp
                    ishft=ix*ix+iy*iy+iz*iz
                    IF(.not.(tzero.and.ishft.eq.0)) THEN
                      ! E1: columns of a_cell are the lattice vectors a_1, a_2, a_3.
                      ! r_image = r + ix*a_1 + iy*a_2 + iz*a_3.
                      rxlm1=xlm+ix*a_cell(1,1)+iy*a_cell(1,2)+iz*a_cell(1,3)
                      rxlm2=ylm+ix*a_cell(2,1)+iy*a_cell(2,2)+iz*a_cell(2,3)
                      rxlm3=zlm+ix*a_cell(3,1)+iy*a_cell(3,2)+iz*a_cell(3,3)
                      erre2=rxlm1*rxlm1+rxlm2*rxlm2+rxlm3*rxlm3
                      rlm=SQRT(erre2)
                      arg=rlm/rckj
                     IF(arg.le.argmax) THEN !addesr,addpre /= 0
                       IF(tzero) THEN
                         esrtzero=0.5d0
                       ELSE
                         esrtzero=1.d0
                       ENDIF
                       addesr=zv2*erfc(arg)/rlm
                       esr=esr+addesr*esrtzero
                       IF(TFOR) THEN
                         ADDPRE=(2.D0*ZV2/SQRT(PI))*EXP(-ARG*ARG)/RCKJ
                         REPAND=ESRTZERO*(ADDESR+ADDPRE)/ERRE2
                         TFION1=TFION1+REPAND*RXLM1
                         TFION2=TFION2+REPAND*RXLM2
                         TFION3=TFION3+REPAND*RXLM3
                         TFION4=TFION4-REPAND*RXLM1
                         TFION5=TFION5-REPAND*RXLM2
                         TFION6=TFION6-REPAND*RXLM3
                      ENDIF
                     ENDIF
                     ENDIF
                  ENDDO  !ixc
                ENDDO    !iyc
              ENDDO      !izc
              IF(TFOR) THEN
                force(1,L,K) = TFION1
                force(2,L,K) = TFION2
                force(3,L,K) = TFION3
                force(1,M,J) = TFION4
                force(2,M,J) = TFION5
                force(3,M,J) = TFION6
              ENDIF
            ENDDO
         1000 CONTINUE
        ENDDO
       
      2000 CONTINUE
    ENDDO
    iat=iat+atom_p_sp(k)
  ENDDO
 
  CALL MPI_GlobSumR2s(Esr)
  CALL tm_stop(TM_E_SR)   ! timing
  END SUBROUTINE
 
  
  SUBROUTINE e_xc
  USE kinds
  USE cell_types, ONLY: nrgrids, cell_volume
  USE electronic_state, ONLY: exc, etxc
  USE constants
  !USE functional
  USE potential
  USE XC
  USE gvectors
  use xc_f03_lib_m
  use mympi
  IMPLICIT NONE
 
 
  integer :: i!, vmajor, vminor, vmicro, func_id = 20
 
  INTEGER nr1,nr2,nr3
  CALL tm_start(TM_E_XC)   ! timing
     nr1=nrgrids(1)
     nr2=nrgrids(2)
     nr3=nrgrids(3)
     exc = cell_volume/dble(nr1*nr2*nr3) * etxc
  CALL tm_stop(TM_E_XC)   ! timing
  END SUBROUTINE
 
!//======================================================================================
!                                  E_hfx CALCULATION
!//======================================================================================
  SUBROUTINE e_hfx
  ! ------------------------------------------------------------------
  USE kinds
  USE parallel_env, ONLY: n_cp_grps, cp_inter_grp, debug, ionode
  USE run_control, ONLY: tfor
  USE cell_types, ONLY: ngpw_l, ngrho_l, nnr1, cell_volume, g0_stat
  USE fft_maps, ONLY: max_fft
  USE electronic_state, ONLY: ehfx, use_ace, status_ace, switch_ace, nstate, orb, dorb, open_shell, &
       nspin_den, occ, ace_dorb, n_el_up, n_el_down, ee
  USE ions_types, ONLY: FORCE
  USE constants
  USE mympi
  USE wfn_initialize
  USE ace_module
  USE cell_opt_types, ONLY: want_stress
  IMPLICIT NONE
 
  INTEGER :: blk, col_blk, col_offset, col_size, hfx_dist, i, ierr, ispin, &
             max_block_size, max_nblks, nblks, nbr_blk,                      &
             row_blk, row_offset, row_size, tick_1, tick_2
 
  INTEGER :: nst, st_offst, n_states(2)
  INTEGER, ALLOCATABLE, DIMENSION(:) :: new_tick_blks, offsets, sizes
 
  TYPE :: hfxc5_t
    INTEGER :: hfx_block_size            = HUGE(0)
    INTEGER :: hfx_distribution          = HUGE(0)
    INTEGER :: recomp_two_int_list_every = HUGE(0)
  END TYPE hfxc5_t
  TYPE(hfxc5_t), SAVE :: hfxc5
 
  TYPE(iterator_t) :: iter
  TYPE(dist_t)     :: dist
  TYPE(list_t)     :: c_list, r_list
  TYPE(pp_t)       :: pp
 
  COMPLEX(dp), ALLOCATABLE, DIMENSION(:,:) :: dorb_hfx,  vpotg
  COMPLEX(dp), POINTER, DIMENSION(:,:) :: psi_col,psi_row
 
  REAL(dp),    ALLOCATABLE, DIMENSION(:,:) :: vpotr
  COMPLEX(dp), ALLOCATABLE, DIMENSION(:)  :: psi_row_pack
  COMPLEX(dp) :: psic(max_fft)
 
  REAL(dp) :: deeq_fnl_hfx(1,1,1)
  COMPLEX(dp), PARAMETER :: zone = (1.0_dp, 0.0_dp)
 
  INTEGER :: ist, ig, ptr,j
  INTEGER :: spin_i1, spin_n, spin_i2
  REAL(dp) :: vhfx
  REAL(dp) :: spin_trace_full, spin_trace_ace, spin_rel
  REAL(dp) :: spin_hfx_norm_sq, spin_diff_norm_sq
  COMPLEX(dp) :: ee_sum
  REAL(dp) :: g0_re, ee_ha
  COMPLEX(dp), ALLOCATABLE :: c2_ace_diag(:,:)
  REAL(dp) :: ehfx_ace, ehfx_full
  REAL(dp) :: c2_hfx_norm_sq, ace_c2_norm_sq, c2_diff_norm_sq
  REAL(dp) :: c2_hfx_norm, ace_c2_norm, c2_diff_norm, c2_relative_error
  REAL(dp), ALLOCATABLE :: m_full(:,:), m_ace(:,:)
  REAL(dp) :: trace_full, trace_ace
  INTEGER :: i_diag, j_diag
  LOGICAL :: do_ace_rebuild, ace_cheap_path
  !EXTERNAL :: gamma_overlap
  CALL tm_start(TM_E_HFX)   ! timing
  ehfx = 0.0_dp
  vhfx = 0.0_dp
 
  !==================================================================
  ! ACE gating. use_ace/status_ace/switch_ace are all set upstream
  ! (yamlread, wfn_opt's SCF loop, md_driver's get_mts_forces) --
  ! e_hfx only reads them here, it never sets use_ace itself.
  !==================================================================
  ace_cheap_path = .FALSE.
  do_ace_rebuild = .FALSE.
 
  IF (use_ace .AND. status_ace) THEN
    CALL ace_initialize
    IF (switch_ace .AND. ace_valid) THEN
      ace_cheap_path = .TRUE.
    ELSE
      do_ace_rebuild = .TRUE.
    ENDIF
  ENDIF
 
  !==================================================================
  ! Cheap path: reuse the existing ACE projector, skip the full
  ! block loop and all its cost entirely.
  !==================================================================
  IF (ace_cheap_path) THEN
    ALLOCATE(dorb_hfx(ngpw_l,nstate), STAT=ierr)
    IF (ierr /= 0) STOP 'e_hfx: ACE cheap-path allocation failed'
    dorb_hfx = (0.0_dp,0.0_dp)
 
    CALL ace_apply(orb,dorb_hfx,ehfx)
    !ehfx = ehfx * cell_volume
    !CALL MPI_GlobSumR2s(ehfx_ace)

    !CALL MPI_GlobSumC2(dorb_hfx, ngpw_l*nstate, cp_inter_grp)  ! NEW -- cross-group combine of the potential 
    CALL add_wfn(ngpw_l, nstate, zone, dorb_hfx, dorb)
    DEALLOCATE(dorb_hfx)
 
    DO i = 1, nstate
      vhfx = vhfx + gamma_dot(ngpw_l, orb(:,i), dorb(:,i))
    ENDDO
  CALL tm_stop(TM_E_HFX)   ! timing
    RETURN
  ENDIF
 
  !==================================================================
  ! Full block loop -- runs when ACE is off entirely, or when ACE
  ! needs a rebuild (switch_ace = .FALSE., or ace_valid still .FALSE.).
  !==================================================================
  n_states = 0
  ! Same-spin pairs only. Block 1 is states 1:n_el_up, block 2 is the rest.
  ! An empty block (n_el_up = 0 for a doublet H atom) is skipped below.
  IF (open_shell .AND. nspin_den == 2) THEN
    n_states(1) = n_el_up
    n_states(2) = n_el_down
  ELSE
    n_states(1) = nstate
    n_states(2) = 0
  ENDIF
 
  hfx_dist       = 1
  max_block_size = 2
 
  nbr_blk   = CEILING(REAL(MAXVAL(n_states), kind=dp) / REAL(max_block_size, kind=dp))
  max_nblks = nbr_blk * (nbr_blk + 1) / 2
 
  IF (.NOT.ALLOCATED(tick_blks)) THEN
    ALLOCATE(tick_blks(max_nblks, nspin_den))
    tick_blks(:,:) = 1
  ELSE
    IF (SIZE(tick_blks,1) /= max_nblks) THEN
      DEALLOCATE(tick_blks)
      ALLOCATE(tick_blks(max_nblks, nspin_den))
      tick_blks(:,:) = 1
    ENDIF
  ENDIF
 
  ALLOCATE(vpotg        (ngrho_l, 2),                      &
           vpotr        (nnr1,    2),                      &
           psi_row      (max_fft, (max_block_size+1)/2),   &
           psi_col      (max_fft, (max_block_size+1)/2),   &
           dorb_hfx       (ngpw_l,  nstate),                 &
           sizes        (nbr_blk),                         &
           offsets      (nbr_blk),                         &
           new_tick_blks(max_nblks),                       &
           psi_row_pack (max_fft)                          )
 
  dorb_hfx = (0.0_dp, 0.0_dp)
  IF (want_stress) CALL hfx_x_gamma_zero()
 
  CALL pp_init  (pp,     max_block_size)
  CALL list_init(r_list, max_block_size)
  CALL list_init(c_list, max_block_size)
 
  DO ispin = 1, nspin_den
 
    nst      = n_states(ispin)
    IF (nst <= 0) CYCLE
    st_offst = 0
    IF (ispin == 2) st_offst = n_states(1)
    nbr_blk = CEILING(REAL(nst, kind=dp) / REAL(max_block_size, kind=dp))
    nblks   = nbr_blk * (nbr_blk + 1) / 2
 
    CALL build_block_info(nst, nbr_blk, max_block_size, offsets, sizes)
    CALL build_dist(dist, nblks, hfx_dist, tick_blks(:,ispin))
    new_tick_blks(:) = 0
    CALL iterator_start(iter, dist)
    CALL tm_start(TM_HFX_PAIRS)   ! timing
 
    DO WHILE (iterator_blocks(iter))
      CALL iterator_next_block(iter, blk)
      CALL ind2sub(blk, row_blk, col_blk)
      row_offset = offsets(row_blk) + st_offst
      col_offset = offsets(col_blk) + st_offst
      row_size   = sizes(row_blk)
      col_size   = sizes(col_blk)
      tick_1 = get_ticks()
      CALL block_filter(thresh, row_offset, row_size, col_offset, col_size, pp, r_list, c_list)
      CALL block_invfft(orb, psi_row, r_list)
      CALL block_invfft(orb, psi_col, c_list)
      CALL hfx_compute_block_new(dorb_hfx, ehfx, occ, vpotg, vpotr, psic, pp, &
           psi_row, psi_col, r_list, c_list, psi_row_pack, thresh, deeq_fnl_hfx, FORCE, tfor)
      tick_2 = get_ticks()
      new_tick_blks(blk) = tick_2 - tick_1
    ENDDO
    CALL tm_stop(TM_HFX_PAIRS)   ! timing
 
  ENDDO
  IF (n_cp_grps > 1) CALL MPI_GlobSumC2(dorb_hfx, ngpw_l*nstate, cp_inter_grp)
 
  !==================================================================
  ! ACE rebuild -- reuses the full dorb_hfx just computed, no extra
  ! block-loop cost. Sets ace_valid = .TRUE. for the next call's
  ! switch_ace = .TRUE. iterations.
  !==================================================================
  IF (do_ace_rebuild) THEN
    CALL ace_build(orb, dorb_hfx)
  ENDIF
  ehfx = ehfx * cell_volume
  CALL MPI_GlobSumR2s(ehfx)
  CALL MPI_GlobSumR2s(ehfx, cp_inter_grp)

  ! Open-shell debug line used by the one-electron self-interaction check.
  ! E_H is the electron-electron Hartree term (G = 0 omitted). The G = 0
  ! piece of the exchange kernel is hfx_scgx(1) on the rank that owns G = 0.
  IF (debug .AND. open_shell) THEN
    ee_sum = ee
    CALL MPI_GlobSumC2s(ee_sum)
    g0_re = 0.0_dp
    IF (g0_stat .AND. ALLOCATED(hfx_scgx)) g0_re = REAL(hfx_scgx(1), KIND=dp)
    CALL MPI_GlobSumR2s(g0_re)
    ee_ha = REAL(ee_sum, KIND=dp) * cell_volume
    IF (ionode) THEN
      WRITE(6,'(A,F24.14)') 'HFX EHARTREE          = ', ee_ha
      WRITE(6,'(A,F24.14)') 'HFX EHFX              = ', ehfx
      WRITE(6,'(A,F24.14)') 'HFX G0 KERNEL         = ', g0_re
      WRITE(6,'(A,F24.14)') 'HFX VOLUME            = ', cell_volume
    END IF
  END IF 
 
  !==================================================================
  ! Optional diagnostic comparison, gated on the existing DEBUG: TRUE
  ! yaml OUTPUT flag, and only on rebuild steps (so it never adds
  ! cost on switch_ace = .TRUE. cheap-path iterations, which RETURN
  ! before reaching here anyway).
  !==================================================================
  IF (debug .AND. do_ace_rebuild) THEN
 
    ALLOCATE(m_full(nstate,nstate), c2_ace_diag(ngpw_l,nstate))
    c2_ace_diag = (0.0_dp,0.0_dp)
 
    CALL gamma_overlap_os(ngpw_l,nstate,nstate,m_full,orb,dorb_hfx)
    CALL MPI_GlobSumR2(m_full,nstate*nstate)
    trace_full = 0.0_dp
    DO i_diag = 1,nstate
      trace_full = trace_full + m_full(i_diag,i_diag)
    END DO
 
    CALL ace_apply(orb,c2_ace_diag,ehfx_ace)
    !ehfx_ace = ehfx_ace * cell_volume
    CALL MPI_GlobSumR2s(ehfx_ace)
 
    ALLOCATE(m_ace(nstate,nstate))
    CALL gamma_overlap_os(ngpw_l,nstate,nstate,m_ace,orb,ace_dorb)
    CALL MPI_GlobSumR2(m_ace,nstate*nstate)
    trace_ace = 0.0_dp
    DO i_diag = 1,nstate
      trace_ace = trace_ace + m_ace(i_diag,i_diag)
    END DO
 
    c2_hfx_norm_sq = 0.0_dp
    ace_c2_norm_sq = 0.0_dp
    c2_diff_norm_sq = 0.0_dp
    DO j_diag = 1,nstate
      DO i_diag = 1,ngpw_l
        c2_hfx_norm_sq  = c2_hfx_norm_sq  + ABS(dorb_hfx(i_diag,j_diag))**2
        ace_c2_norm_sq  = ace_c2_norm_sq  + ABS(ace_dorb(i_diag,j_diag))**2
        c2_diff_norm_sq = c2_diff_norm_sq + &
             ABS(dorb_hfx(i_diag,j_diag)-ace_dorb(i_diag,j_diag))**2
      END DO
    END DO
    CALL MPI_GlobSumR2s(c2_hfx_norm_sq)
    CALL MPI_GlobSumR2s(ace_c2_norm_sq)
    CALL MPI_GlobSumR2s(c2_diff_norm_sq)
 
    c2_hfx_norm  = SQRT(c2_hfx_norm_sq)
    ace_c2_norm  = SQRT(ace_c2_norm_sq)
    c2_diff_norm = SQRT(c2_diff_norm_sq)
    IF (c2_hfx_norm > 0.0_dp) THEN
      c2_relative_error = c2_diff_norm / c2_hfx_norm
    ELSE
      c2_relative_error = 0.0_dp
    ENDIF
 
    IF (ionode) THEN
      WRITE(6,'(A)') '============================================================'
      WRITE(6,'(A)') 'ACE DIAGNOSTIC COMPARISON (rebuild step)'
      WRITE(6,'(A,F24.14)') 'Full HFX energy      = ', ehfx
      WRITE(6,'(A,F24.14)') 'ACE energy            = ', ehfx_ace
      WRITE(6,'(A,F24.14)') 'Energy difference     = ', ehfx - ehfx_ace
      WRITE(6,'(A,F24.14)') 'Full gamma_overlap trace      = ', trace_full
      WRITE(6,'(A,F24.14)') 'ACE gamma_overlap trace       = ', trace_ace
      WRITE(6,'(A,F24.14)') 'dorb HFX norm           = ', c2_hfx_norm
      WRITE(6,'(A,F24.14)') 'ACE dorb norm           = ', ace_c2_norm
      WRITE(6,'(A,F24.14)') 'dorb difference norm    = ', c2_diff_norm
      WRITE(6,'(A,F24.14)') 'Relative dorb error     = ', c2_relative_error
      WRITE(6,'(A)') '============================================================'
    END IF

    ! Same gamma_overlap_os matrices, reported per spin block. Closed-shell output
    ! above is unchanged; this block runs only for unrestricted HFX.
    IF (open_shell .AND. nspin_den == 2) THEN
      DO ispin = 1, 2
        IF (ispin == 1) THEN
          spin_i1 = 1
          spin_n = n_el_up
        ELSE
          spin_i1 = n_el_up + 1
          spin_n = n_el_down
        END IF
        IF (spin_n <= 0) CYCLE
        spin_i2 = spin_i1 + spin_n - 1
        spin_trace_full = 0.0_dp
        spin_trace_ace = 0.0_dp
        DO i_diag = spin_i1, spin_i2
          spin_trace_full = spin_trace_full + m_full(i_diag,i_diag)
          spin_trace_ace = spin_trace_ace + m_ace(i_diag,i_diag)
        END DO
        spin_hfx_norm_sq = 0.0_dp
        spin_diff_norm_sq = 0.0_dp
        DO j_diag = spin_i1, spin_i2
          DO i_diag = 1, ngpw_l
            spin_hfx_norm_sq = spin_hfx_norm_sq + ABS(dorb_hfx(i_diag,j_diag))**2
            spin_diff_norm_sq = spin_diff_norm_sq + &
                 ABS(dorb_hfx(i_diag,j_diag)-ace_dorb(i_diag,j_diag))**2
          END DO
        END DO
        CALL MPI_GlobSumR2s(spin_hfx_norm_sq)
        CALL MPI_GlobSumR2s(spin_diff_norm_sq)
        IF (spin_hfx_norm_sq > 0.0_dp) THEN
          spin_rel = SQRT(spin_diff_norm_sq) / SQRT(spin_hfx_norm_sq)
        ELSE
          spin_rel = 0.0_dp
        END IF
        IF (ionode) THEN
          WRITE(6,'(A)') '------------------------------------------------------------'
          WRITE(6,'(A,I1)') 'ACE DIAGNOSTIC SPIN BLOCK ', ispin
          WRITE(6,'(A,F24.14)') 'Full HFX energy      = ', -0.5_dp*spin_trace_full
          WRITE(6,'(A,F24.14)') 'ACE energy            = ', -0.5_dp*spin_trace_ace
          WRITE(6,'(A,F24.14)') 'Energy difference     = ', &
               -0.5_dp*(spin_trace_full - spin_trace_ace)
          WRITE(6,'(A,F24.14)') 'Relative dorb error     = ', spin_rel
          WRITE(6,'(A)') '------------------------------------------------------------'
        END IF
      END DO
    END IF

    DEALLOCATE(m_full, m_ace, c2_ace_diag)
  ENDIF
 
  !==================================================================
  ! Cleanup + wire the full-HFX result into the module outputs.
  ! This is the fix for Bug 2: dorb_hfx here is genuinely whatever
  ! this call decided to compute (full exact exchange), and it is
  ! the only path that reaches this point, so wiring it into dorb/ehfx
  ! unconditionally here is now correct -- the ACE cheap path already
  ! RETURNed earlier with its own dorb/ehfx.
  !==================================================================
  IF (ALLOCATED(vpotg))        DEALLOCATE(vpotg)
  IF (ALLOCATED(vpotr))        DEALLOCATE(vpotr)
  DEALLOCATE(psi_row)
  DEALLOCATE(psi_col)
  IF (ALLOCATED(sizes))         DEALLOCATE(sizes)
  IF (ALLOCATED(offsets))       DEALLOCATE(offsets)
  IF (ALLOCATED(new_tick_blks)) DEALLOCATE(new_tick_blks)
  IF (ALLOCATED(psi_row_pack))  DEALLOCATE(psi_row_pack)
  pp%n_pp = 0
  IF (ALLOCATED(pp%pp_ptr)) DEALLOCATE(pp%pp_ptr)
  IF (ALLOCATED(pp%pp))     DEALLOCATE(pp%pp)
  r_list%n = 0
  IF (ALLOCATED(r_list%a))         DEALLOCATE(r_list%a)
  IF (ALLOCATED(r_list%r))         DEALLOCATE(r_list%r)
  IF (ALLOCATED(r_list%stored_in)) DEALLOCATE(r_list%stored_in)
  c_list%n = 0
  IF (ALLOCATED(c_list%a))         DEALLOCATE(c_list%a)
  IF (ALLOCATED(c_list%r))         DEALLOCATE(c_list%r)
  IF (ALLOCATED(c_list%stored_in)) DEALLOCATE(c_list%stored_in)
  IF (ASSOCIATED(dist%dist))   DEALLOCATE(dist%dist)
 
  CALL add_wfn(ngpw_l, nstate, zone, dorb_hfx, dorb)
  DEALLOCATE(dorb_hfx)
 
  DO i = 1, nstate
    vhfx = vhfx + gamma_dot(ngpw_l, orb(:,i), dorb(:,i))
  ENDDO
 
  CALL tm_stop(TM_E_HFX)   ! timing
  END SUBROUTINE e_hfx
  ! ==================================================================
  SUBROUTINE build_block_info(n, nbr_blk, blk_size, offsets, sizes)
  ! ==================================================================
  INTEGER, INTENT(in)                :: n, nbr_blk, blk_size
  INTEGER, DIMENSION(:), INTENT(out) :: offsets, sizes
  INTEGER                            :: blk
 
  IF (SIZE(offsets) < nbr_blk) write(6,*)'size of array not valid'
  IF (SIZE(sizes)   < nbr_blk) write(6,*)'size of array not valid'
 
  offsets(1) = 1
  DO blk = 1, nbr_blk-1
    offsets(blk+1) = offsets(blk) + blk_size
    sizes(blk)     = blk_size
  ENDDO
  IF (nbr_blk > 0) sizes(nbr_blk) = n - offsets(nbr_blk) + 1
 
  END SUBROUTINE build_block_info
 
  ! ==================================================================
  SUBROUTINE build_dist(dist, nblks, TYPE, dist_costs)
  ! ==================================================================
  USE kinds
  USE parallel_env, ONLY: n_cp_grps, cp_grp_id
  USE constants
  USE mympi
  IMPLICIT NONE
 
  TYPE(dist_t)                        :: dist
  INTEGER, INTENT(in)                 :: nblks, TYPE
  INTEGER, DIMENSION(:), INTENT(in)   :: dist_costs
 
  CHARACTER(*), PARAMETER :: procedureN = 'build_dist'
  INTEGER :: blk, i, nbr
  INTEGER, ALLOCATABLE, DIMENSION(:) :: nblks_per_bin
  TYPE(heap_t) :: heap
 
  dist%TYPE      = TYPE
  dist%nblks_loc = 0
  dist%nblks     = nblks
  
  IF (ASSOCIATED(dist%dist)) DEALLOCATE(dist%dist)
  !NULLIFY(dist%dist)
 
  SELECT CASE(TYPE)
  CASE(hfx_dist_block_cyclic)
  ! Block-cyclic partition of the nblks block indices ACROSS CP GROUPS
  ! (CPMD: parai%cp_inter_me / parai%cp_nogrp). Every rank within a
  ! group gets the SAME list -- the FFTs inside a block are collective
  ! over the group's own cp_grp communicator, so only the GROUP-level
  ! assignment differs, never the rank-level one.
  dist%nblks_loc = dist%nblks / n_cp_grps
  IF (cp_grp_id < MOD(dist%nblks, n_cp_grps)) dist%nblks_loc = dist%nblks_loc + 1
  ALLOCATE(dist%dist(dist%nblks_loc))
  DO i = 1, dist%nblks_loc
    blk          = cp_grp_id + 1 + (i-1)*n_cp_grps
    dist%dist(i) = blk
  ENDDO
  CASE(hfx_dist_dynamic)
  CASE default
  END SELECT
 
  END SUBROUTINE build_dist
 
  ! ==================================================================
  SUBROUTINE iterator_start(iter, dist)
  ! ==================================================================
  TYPE(iterator_t) :: iter
  TYPE(dist_t)     :: dist
 
  iter%blk_count     = 0
  iter%max_blk_count = dist%nblks_loc
  iter%dist          => dist%dist
 
  END SUBROUTINE iterator_start
 
  ! ==================================================================
  PURE SUBROUTINE sub2ind(r, c, ij)
  ! ==================================================================
  INTEGER, INTENT(in)  :: r, c
  INTEGER, INTENT(out) :: ij
  INTEGER              :: i, j
 
  i  = MIN(c,r)
  j  = MAX(c,r)
  ij = j*(j-1)/2 + i
 
  END SUBROUTINE sub2ind
 
  ! ==================================================================
  PURE SUBROUTINE ind2sub(i, r, c)
  ! ==================================================================
  USE kinds
  INTEGER, INTENT(in)  :: i
  INTEGER, INTENT(out) :: r, c
 
  c = CEILING((-1.0_dp + SQRT(1.0_dp + 8.0_dp*REAL(i,kind=dp))) / 2.0_dp)
  r = i - c*(c-1)/2
 
  END SUBROUTINE ind2sub
 
  ! ==================================================================
  SUBROUTINE ind2sub_rect(n, i, r, c)
  ! ==================================================================
  USE kinds
  INTEGER, INTENT(in)  :: n, i
  INTEGER, INTENT(out) :: r, c
 
  c = CEILING(REAL(i,kind=dp) / REAL(n,kind=dp))
  r = i - (c-1)*n
 
  END SUBROUTINE ind2sub_rect
 
  ! ==================================================================
  INTEGER FUNCTION get_ticks()
  ! ==================================================================
  INTEGER :: count
  INTEGER, SAVE :: count_max, count_rate, cycles=-666, last_count
 
  IF (cycles == -666) THEN
    CALL SYSTEM_CLOCK(count, count_rate, count_max)
    cycles = 0; last_count = 0
  ENDIF
  CALL SYSTEM_CLOCK(count)
  IF (count < last_count) THEN
    IF (last_count-count < count_max/100) THEN
      count = last_count
    ELSE
      cycles = cycles + 1
    ENDIF
  ENDIF
  last_count = count
  get_ticks  = count + cycles*count_max
 
  END FUNCTION get_ticks
 
  ! ==================================================================
  LOGICAL FUNCTION iterator_blocks(iter)
  ! ==================================================================
  TYPE(iterator_t) :: iter
 
  iter%blk_count  = iter%blk_count + 1
  iterator_blocks = iter%blk_count <= iter%max_blk_count
 
  END FUNCTION iterator_blocks
 
  ! ==================================================================
  SUBROUTINE iterator_next_block(iter, blk)
  ! ==================================================================
  TYPE(iterator_t)      :: iter
  INTEGER, INTENT(out)  :: blk
 
  blk = iter%dist(iter%blk_count)
 
  END SUBROUTINE iterator_next_block
 
  ! ==================================================================
  SUBROUTINE block_filter(thresh, row_offset, row_size, col_offset, col_size, pp, r_list, c_list)
  ! ==================================================================
  TYPE(thresh_t), INTENT(inout) :: thresh
  INTEGER, INTENT(in)           :: row_offset, row_size, col_offset, col_size
  TYPE(pp_t),   INTENT(inout)   :: pp
  TYPE(list_t), INTENT(inout)   :: r_list, c_list
 
  CHARACTER(*), PARAMETER :: procedureN = 'block_filter'
  LOGICAL,      PARAMETER :: FORCE_DENSE = .FALSE.
 
  INTEGER :: c, i_batch, n_batch, p, r, row_batch(row_size)
  LOGICAL :: col_is_present(col_size), row_is_present(row_size)
 
  row_is_present(:) = .FALSE.
  col_is_present(:) = .FALSE.
  pp%pp(:,:)    = HUGE(0)
  pp%pp_ptr(:)  = HUGE(0)
  pp%r_offset   = row_offset
  pp%c_offset   = col_offset
  pp%n_pp       = 0
  p             = 1
 
  col_loop: DO c = 1, col_size
    n_batch = 0
    row_loop: DO r = 1, row_size
      !if screen
      n_batch          = n_batch + 1
      row_batch(n_batch) = r
      row_is_present(r)  = .TRUE.
      col_is_present(c)  = .TRUE.
    ENDDO row_loop
 
    batch_loop: DO i_batch = 1, n_batch, 2
      pp%n_pp          = pp%n_pp + 1
      pp%pp_ptr(pp%n_pp) = p
      IF (i_batch == n_batch) THEN
        pp%pp(1,p) = row_batch(i_batch)
        pp%pp(2,p) = c
        p = p + 1
      ELSE
        pp%pp(1,p  ) = row_batch(i_batch)
        pp%pp(1,p+1) = row_batch(i_batch+1)
        pp%pp(2,p  ) = c
        pp%pp(2,p+1) = c
        p = p + 2
      ENDIF
    ENDDO batch_loop
 
  ENDDO col_loop
  pp%pp_ptr(pp%n_pp+1) = p
 
  ! unique rows
  r_list%n = 0
  DO r = 1, row_size
    IF (row_is_present(r)) THEN
      r_list%n            = r_list%n + 1
      r_list%r(r_list%n)  = r
      r_list%a(r_list%n)  = row_offset + r - 1
    ENDIF
  ENDDO
 
  ! unique cols
  c_list%n = 0
  DO c = 1, col_size
    IF (col_is_present(c)) THEN
      c_list%n            = c_list%n + 1
      c_list%r(c_list%n)  = c
      c_list%a(c_list%n)  = col_offset + c - 1
    ENDIF
  ENDDO
 
  END SUBROUTINE block_filter
 
  ! ==================================================================
  SUBROUTINE pp_init(pp, max_entry)
  ! ==================================================================
  TYPE(pp_t), INTENT(inout) :: pp
  INTEGER,    INTENT(in)    :: max_entry
  CHARACTER(*), PARAMETER   :: procedureN = 'pp_init'
  INTEGER :: ierr
 
  pp%n_pp = 0
  ALLOCATE(pp%pp_ptr(max_entry**2+1), pp%pp(2,max_entry**2), STAT=ierr)
  pp%pp_ptr(:)  = HUGE(0)
  pp%pp(:,:)    = HUGE(0)
 
  END SUBROUTINE pp_init
 
  ! ==================================================================
  SUBROUTINE pp_destroy(pp)
  ! ==================================================================
  TYPE(pp_t), INTENT(inout) :: pp
  CHARACTER(*), PARAMETER   :: procedureN = 'pp_destroy'
  INTEGER :: ierr
 
  pp%n_pp = 0
  DEALLOCATE(pp%pp_ptr, pp%pp, STAT=ierr)
 
  END SUBROUTINE pp_destroy
 
  ! ==================================================================
  SUBROUTINE list_init(list, max_list_size)
  ! ==================================================================
  TYPE(list_t), INTENT(inout) :: list
  INTEGER,      INTENT(in)    :: max_list_size
  CHARACTER(*), PARAMETER     :: procedureN = 'list_init'
  INTEGER :: ierr
 
  list%n = 0
  ALLOCATE(list%a(max_list_size), list%r(max_list_size), &
           list%stored_in(max_list_size), STAT=ierr)
  list%a(:)         = HUGE(0)
  list%r(:)         = HUGE(0)
  list%stored_in(:) = HUGE(0)
 
  END SUBROUTINE list_init
 
  ! ==================================================================
  SUBROUTINE list_destroy(list)
  ! ==================================================================
  TYPE(list_t), INTENT(inout) :: list
  CHARACTER(*), PARAMETER     :: procedureN = 'list_destroy'
  INTEGER :: ierr
 
  list%n = 0
  DEALLOCATE(list%a, list%r, list%stored_in, STAT=ierr)
 
  END SUBROUTINE list_destroy
 
  ! ==================================================================
  SUBROUTINE block_invfft(ce0, psis, list)
  ! ------------------------------------------------------------------
  USE kinds, ONLY: dp
  USE fft_interface
  IMPLICIT NONE
 
  COMPLEX(dp),               INTENT(in)    :: ce0(:,:)
  COMPLEX(dp), pointer,       INTENT(INOUT) :: psis(:,:)
  TYPE(list_t),              INTENT(inout) :: list
 
  COMPLEX(dp), PARAMETER :: zone = (1.0_dp, 0.0_dp)
 
  COMPLEX(dp), POINTER :: col_ptr(:) => NULL()
 
  INTEGER :: i0_a, i0_r, i1_a, i1_r, l, nbr_ffts, ptr, fft_len
 
  !fft_len = SIZE(psis, 1)
 
    !IF (ASSOCIATED(col_ptr))  DEALLOCATE(col_ptr)
    ! ALLOCATE(col_ptr(max_fft))!
 
  ptr      = 1
  nbr_ffts = 0
 
  DO l = 1, list%n, 2
    psis(:,ptr) = (0.0_dp, 0.0_dp)
    IF (l == list%n) THEN
      i0_a = list%a(l)
      i0_r = list%r(l)
      list%stored_in(i0_r) = ptr
      CALL set_psi_1_state_g(zone, ce0(:,i0_a), psis(:,ptr))
    ELSE
      i0_a = list%a(l);   i1_a = list%a(l+1)
      i0_r = list%r(l);   i1_r = list%r(l+1)
      list%stored_in(i0_r) =  ptr
      list%stored_in(i1_r) = -ptr
      CALL set_psi_2_states_g(ce0(:,i0_a), ce0(:,i1_a), psis(:,ptr))
    ENDIF
    nbr_rwfn_precomputed = nbr_rwfn_precomputed + 1
    nbr_ffts = nbr_ffts + 1
    ptr      = ptr + 1
  ENDDO
 
  DO ptr = 1, nbr_ffts
   NULLIFY(col_ptr)
    col_ptr => psis(:,ptr)
    CALL fft_backward(col_ptr, .TRUE.)
    ! array-section copy into scratch (no element loop)
   ! col_ptr(1:max_fft) = psis(1:max_fft, ptr)
   !  CALL fft_backward(psis(:, ptr),.TRUE.)
   ! DO l = 1, fft_len
   !  psis(l,ptr) = col_ptr(l)
   ! ENDDO
  ENDDO
  NULLIFY(col_ptr)
  !deallocate(col_ptr)
  END SUBROUTINE block_invfft
 
  ! ==================================================================
  SUBROUTINE set_psi_1_state_g(alpha, c1, p_si)
  ! ==================================================================
  USE kinds
  USE cell_types, ONLY: NGPW_L, g0_stat
  USE fft_maps, ONLY: map_grid1d_p_pw, map_grid1d_m_pw
  USE fft_interface
  USE constants
  IMPLICIT NONE
 
  COMPLEX(dp) :: alpha, c1(:), p_si(:)
  COMPLEX(dp), PARAMETER :: zone = (1.0_dp, 0.0_dp)
  INTEGER :: ig
 
  IF (alpha.EQ.zone) THEN
    DO ig = 1, NGPW_L
      p_si(map_grid1d_p_pw(ig)) = c1(ig)
      p_si(map_grid1d_m_pw(ig)) = CONJG(c1(ig))
    ENDDO
    IF (g0_stat) p_si(map_grid1d_p_pw(1)) = c1(1)
  ENDIF
 
  END SUBROUTINE set_psi_1_state_g
 
  ! ==================================================================
  SUBROUTINE set_psi_2_states_g(ce1, ce2, ppsi)
  ! ==================================================================
  USE kinds
  USE cell_types, ONLY: ngpw_l, g0_stat
  USE fft_maps, ONLY: map_grid1d_p_pw, map_grid1d_m_pw
  USE fft_interface
  USE constants
  IMPLICIT NONE
 
  COMPLEX(dp) :: ce1(:), ce2(:), Ppsi(:)
  INTEGER     :: ig
 
  DO ig = 1, ngpw_l
    Ppsi(map_grid1d_p_pw(ig)) = ce1(ig) + uimag*ce2(ig)
    Ppsi(map_grid1d_m_pw(ig)) = CONJG(ce1(ig)) + uimag*CONJG(ce2(ig))
  ENDDO
  IF (g0_stat) Ppsi(map_grid1d_p_pw(1)) = ce1(1) + uimag*ce2(1)
 
  END SUBROUTINE set_psi_2_states_g
 
  ! ==================================================================
  SUBROUTINE hfx_compute_block_new(dorb_hfx, ehfx, occ, vpotg, vpotr, psic, pp, &
       psi_row, psi_col, r_list, c_list, psi_row_pack, thresh, deeq_fnl_hfx, fion, tfor)
  ! ==================================================================
  USE kinds
  USE parallel_env, ONLY: icpu
  USE cell_types, ONLY: nnr1
  USE electronic_state, ONLY: open_shell, hfx_scale
  USE constants
  USE mympi
  IMPLICIT NONE
 
  COMPLEX(dp), INTENT(INOUT) :: dorb_hfx(:,:)
  REAL(dp),    INTENT(INOUT) :: ehfx
  REAL(dp),    INTENT(IN)    :: occ(:)
  COMPLEX(dp), INTENT(INOUT) :: vpotg(:,:), psic(:)
  COMPLEX(dp), INTENT(INOUT) :: psi_col(:,:), psi_row(:,:)
  REAL(dp),    INTENT(INOUT) :: fion(:,:,:)
  REAL(dp),    INTENT(INOUT) :: deeq_fnl_hfx(:,:,:), vpotr(:,:)
  LOGICAL,     INTENT(IN)    :: tfor
  TYPE(pp_t),    INTENT(in)    :: pp
  TYPE(list_t),  INTENT(in)    :: r_list, c_list
  COMPLEX(dp), DIMENSION(:), INTENT(inout) :: psi_row_pack
  TYPE(thresh_t), INTENT(inout) :: thresh
 
  REAL(dp) :: pfl, pfx1, pfx2, EHFX_loc_1, EHFX_loc_2, EHFX_nothresh_1, EHFX_nothresh_2
  INTEGER  :: r1, r2, c, i0, i1, n, p, r1_r, r2_r, c_r
  INTEGER  :: c_pt, r1_pt, r2_pt
  LOGICAL  :: c_in_re, r1_in_re, r2_in_re
 
  IF (open_shell) THEN
    pfl = 0.50_dp
  ELSE
    pfl = 0.25_dp
  ENDIF
  !IF (cntl%thybrid) pfl = pfl * func3%phfx
  pfl = pfl * hfx_scale 
  psi_row_pack(:) = (0.0_dp,0.0_dp)
 
  DO p = 1, pp%n_pp
    n  = pp%pp_ptr(p+1) - pp%pp_ptr(p)
    r1 = 0; r2 = 0
 
    IF (n == 1) THEN
      i0      = pp%pp_ptr(p)
      r1_r    = pp%pp(1,i0)
      r1      = r1_r + pp%r_offset - 1
      r1_pt   = ABS(r_list%stored_in(r1_r))
      r1_in_re = r_list%stored_in(r1_r) > 0
      c_r     = pp%pp(2,i0)
      c       = c_r + pp%c_offset - 1
      c_pt    = ABS(c_list%stored_in(c_r))
      c_in_re = c_list%stored_in(c_r) > 0
      IF (r1_in_re) THEN
        CALL copy_re_to_re(nnr1, psi_row(:,r1_pt), psi_row_pack)
      ELSE
        CALL copy_im_to_re(nnr1, psi_row(:,r1_pt), psi_row_pack)
      ENDIF
 
    ELSEIF (n == 2) THEN
      i0      = pp%pp_ptr(p)
      i1      = pp%pp_ptr(p) + 1
      r1_r    = pp%pp(1,i0);  r2_r = pp%pp(1,i1)
      r1      = r1_r + pp%r_offset - 1
      r2      = r2_r + pp%r_offset - 1
      r1_pt   = ABS(r_list%stored_in(r1_r))
      r2_pt   = ABS(r_list%stored_in(r2_r))
      r1_in_re = r_list%stored_in(r1_r) > 0
      r2_in_re = r_list%stored_in(r2_r) > 0
      c_r     = pp%pp(2,i0)
      c       = c_r + pp%c_offset - 1
      c_pt    = ABS(c_list%stored_in(c_r))
      c_in_re = c_list%stored_in(c_r) > 0
      IF (r1_in_re) THEN
        CALL copy_re_to_re(nnr1, psi_row(:,r1_pt), psi_row_pack)
      ELSE
        CALL copy_im_to_re(nnr1, psi_row(:,r1_pt), psi_row_pack)
      ENDIF
      IF (r2_in_re) THEN
        CALL copy_re_to_im(nnr1, psi_row(:,r2_pt), psi_row_pack)
      ELSE
        CALL copy_im_to_im(nnr1, psi_row(:,r2_pt), psi_row_pack)
      ENDIF
    ENDIF
 
    IF (r1 > c) r1 = 0
    IF (r2 > c) r2 = 0
    IF (r1 /= 0 .OR. r2 /= 0) CALL evaluate_pair()
 
  ENDDO
 
  CONTAINS
 
    SUBROUTINE evaluate_pair()
    EHFX_loc_1 = 0.0_dp;  EHFX_loc_2 = 0.0_dp
    EHFX_nothresh_1 = 0.0_dp;  EHFX_nothresh_2 = 0.0_dp
 
    IF (r1 /= 0 .AND. r2 /= 0) THEN
      nbr_integrals = nbr_integrals + 2
      pfx1 = pfl * occ(c) * occ(r1)
      pfx2 = pfl * occ(c) * occ(r2)
      IF (c == r1) THEN
        CALL hfxaa_new(EHFX_loc_1, EHFX_nothresh_1, pfx1, psi_col(:,c_pt), c_in_re, &
             vpotg(:,1), vpotr(:,1), psic, dorb_hfx(:,c), c, occ, deeq_fnl_hfx, fion, tfor)
        ehfx = ehfx + EHFX_loc_1
        CALL hfxab_new(EHFX_loc_1, EHFX_nothresh_1, pfx2, psi_col(:,c_pt), c_in_re, &
             psi_row_pack, .FALSE., vpotg(:,1), vpotr(:,1), psic, dorb_hfx(:,c), dorb_hfx(:,r2), &
             c, r2, occ, deeq_fnl_hfx, fion, tfor)
        ehfx = ehfx + EHFX_loc_1
      ELSEIF (c == r2) THEN
        CALL hfxaa_new(EHFX_loc_1, EHFX_nothresh_1, pfx2, psi_col(:,c_pt), c_in_re, &
             vpotg(:,1), vpotr(:,1), psic, dorb_hfx(:,c), c, occ, deeq_fnl_hfx, fion, tfor)
        ehfx = ehfx + EHFX_loc_1
        CALL hfxab_new(EHFX_loc_1, EHFX_nothresh_1, pfx1, psi_col(:,c_pt), c_in_re, &
             psi_row_pack, .TRUE., vpotg(:,1), vpotr(:,1), psic, dorb_hfx(:,c), dorb_hfx(:,r1), &
             c, r1, occ, deeq_fnl_hfx, fion, tfor)
        ehfx = ehfx + EHFX_loc_1
      ELSE
        CALL hfxab2_new(EHFX_loc_1, EHFX_loc_2, EHFX_nothresh_1, EHFX_nothresh_2, &
             pfx1, pfx2, psi_col(:,c_pt), c_in_re, psi_row_pack, vpotg, vpotr, &
             psic, dorb_hfx(:,c), dorb_hfx(:,r1), dorb_hfx(:,r2), c, r1, r2, &
             occ, deeq_fnl_hfx, fion, tfor)
        ehfx = ehfx + EHFX_loc_1 + EHFX_loc_2
      ENDIF
 
    ELSEIF (r1 /= 0 .AND. r2 == 0) THEN
      nbr_integrals = nbr_integrals + 1
      pfx1 = pfl * occ(c) * occ(r1)
      IF (c == r1) THEN
        CALL hfxaa_new(EHFX_loc_1, EHFX_nothresh_1, pfx1, psi_col(:,c_pt), c_in_re, &
             vpotg(:,1), vpotr(:,1), psic, dorb_hfx(:,c), c, occ, deeq_fnl_hfx, fion, tfor)
        ehfx = ehfx + EHFX_loc_1
      ELSE
        CALL hfxab_new(EHFX_loc_1, EHFX_nothresh_1, pfx1, psi_col(:,c_pt), c_in_re, &
             psi_row_pack, .TRUE., vpotg(:,1), vpotr(:,1), psic, dorb_hfx(:,c), dorb_hfx(:,r1), &
             c, r1, occ, deeq_fnl_hfx, fion, tfor)
        ehfx = ehfx + EHFX_loc_1
      ENDIF
 
    ELSEIF (r1 == 0 .AND. r2 /= 0) THEN
      nbr_integrals = nbr_integrals + 1
      pfx2 = pfl * occ(c) * occ(r2)
      IF (c == r2) THEN
        CALL hfxaa_new(EHFX_loc_1, EHFX_nothresh_1, pfx2, psi_col(:,c_pt), c_in_re, &
             vpotg(:,1), vpotr(:,1), psic, dorb_hfx(:,c), c, occ, deeq_fnl_hfx, fion, tfor)
        ehfx = ehfx + EHFX_loc_1
      ELSE
        CALL hfxab_new(EHFX_loc_1, EHFX_nothresh_1, pfx2, psi_col(:,c_pt), c_in_re, &
             psi_row_pack, .FALSE., vpotg(:,1), vpotr(:,1), psic, dorb_hfx(:,c), dorb_hfx(:,r2), &
             c, r2, occ, deeq_fnl_hfx, fion, tfor)
        ehfx = ehfx + EHFX_loc_1
      ENDIF
    ENDIF
 
    END SUBROUTINE evaluate_pair
 
  END SUBROUTINE hfx_compute_block_new
 
  ! ==================================================================
  SUBROUTINE copy_to_re(n, a, b)
  ! ==================================================================
  INTEGER(8),     INTENT(in)    :: n
  REAL(dp),    INTENT(in)    :: a(:)
  COMPLEX(dp), INTENT(inout) :: b(:)
  INTEGER :: i
  DO i = 1, n
    b(i) = CMPLX(REAL(a(i),KIND=dp), AIMAG(b(i)), KIND=dp)
  ENDDO
  END SUBROUTINE copy_to_re
 
  ! ==================================================================
  SUBROUTINE copy_re_to_re(n, a, b)
  ! ==================================================================
  INTEGER(8),     INTENT(in)    :: n
  COMPLEX(dp), INTENT(in)    :: a(:)
  COMPLEX(dp), INTENT(inout) :: b(:)
  INTEGER :: i
  DO i = 1, n
    b(i) = CMPLX(REAL(a(i),KIND=dp), AIMAG(b(i)), KIND=dp)
  ENDDO
  END SUBROUTINE copy_re_to_re
 
  ! ==================================================================
  SUBROUTINE copy_im_to_re(n, a, b)
  ! ==================================================================
  INTEGER(8),     INTENT(in)    :: n
  COMPLEX(dp), INTENT(in)    :: a(:)
  COMPLEX(dp), INTENT(inout) :: b(:)
  INTEGER :: i
  DO i = 1, n
    b(i) = CMPLX(AIMAG(a(i)), AIMAG(b(i)), KIND=dp)
  ENDDO
  END SUBROUTINE copy_im_to_re
 
  ! ==================================================================
  SUBROUTINE copy_re_to_im(n, a, b)
  ! ==================================================================
  INTEGER(8),     INTENT(in)    :: n
  COMPLEX(dp), INTENT(in)    :: a(:)
  COMPLEX(dp), INTENT(inout) :: b(:)
  INTEGER :: i
  DO i = 1, n
    b(i) = CMPLX(REAL(b(i),KIND=dp), REAL(a(i),KIND=dp), KIND=dp)
  ENDDO
  END SUBROUTINE copy_re_to_im
 
  ! ==================================================================
  SUBROUTINE copy_im_to_im(n, a, b)
  ! ==================================================================
  INTEGER(8),     INTENT(in)    :: n
  COMPLEX(dp), INTENT(in)    :: a(:)
  COMPLEX(dp), INTENT(inout) :: b(:)
  INTEGER :: i
  DO i = 1, n
    b(i) = CMPLX(REAL(b(i),KIND=dp), AIMAG(a(i)), KIND=dp)
  ENDDO
  END SUBROUTINE copy_im_to_im
 
  ! ==================================================================
  SUBROUTINE hfxaa_new(ehfx, ehfx_nothresh, pf, psia, a_stored_in_real, &
       vpotg, vpotr, psic, c2a, ia, f, deeq_fnl_hfx, fion, tfor)
  ! ------------------------------------------------------------------
  USE parallel_env, ONLY: icpu
  USE cell_types, ONLY: nnr1, ngrho_l
  USE fft_maps, ONLY: max_fft, map_grid1d_p, map_grid1d_p_pw
  USE fft_interface
  USE mympi
  IMPLICIT NONE
 
  REAL(dp),    INTENT(OUT)   :: ehfx, ehfx_nothresh
  REAL(dp),    INTENT(IN)    :: pf
  COMPLEX(dp), INTENT(INOUT) :: psia(:), c2a(:)
  COMPLEX(dp), TARGET, INTENT(INOUT) :: psic(:), vpotg(:)
  LOGICAL,     INTENT(IN)    :: a_stored_in_real, tfor
  REAL(dp),    INTENT(IN)    :: f(:)
  REAL(dp),    INTENT(INOUT) :: vpotr(:), fion(:,:,:), deeq_fnl_hfx(:,:,:)
  INTEGER,     INTENT(IN)    :: ia
 
  REAL(dp), PARAMETER :: ef = 1.0_dp
  INTEGER :: ir
 
  COMPLEX(dp), POINTER, SAVE :: work(:) => NULL()
 
  IF (.NOT. ASSOCIATED(work)) ALLOCATE(work(max_fft))
  work          = (0.0_dp, 0.0_dp)
  ehfx_nothresh = 0.0_dp
 
  CALL hfx_get_pair_density(psia, psia, work, a_stored_in_real, &
       b_stored_in_real=a_stored_in_real)
  CALL fft_forward(work)
  CALL hfxaa_ab_get_ehfx(work, vpotg, pf, ef, ehfx_nothresh, ia, ia)
  ehfx = ehfx_nothresh
  CALL hfx_set_vpotg(work, vpotg)
  CALL fft_backward(work)
  CALL hfx_set_vpotr(work, vpotr)
  CALL hfx_get_potential(psia, psia, work, vpotr, a_stored_in_real)
  CALL fft_forward(work,.TRUE.)
  CALL hfx_get_dorb(work, c2a)
 
END SUBROUTINE hfxaa_new  
 
  ! ==================================================================
  SUBROUTINE hfxab_new(ehfx, ehfx_nothresh, pf, psia, a_stored_in_real, &
       psib, b_stored_in_real, vpotg, vpotr, psic, c2a, c2b, ia, ib, f, &
       deeq_fnl_hfx, fion, tfor)
  ! ------------------------------------------------------------------
  USE cell_types, ONLY: nnr1
  USE fft_maps, ONLY: max_fft
  USE fft_interface
  IMPLICIT NONE
 
  REAL(dp),    INTENT(OUT)   :: ehfx, ehfx_nothresh
  REAL(dp),    INTENT(IN)    :: pf
  LOGICAL,     INTENT(IN)    :: a_stored_in_real, b_stored_in_real, tfor
  COMPLEX(dp), INTENT(INOUT) :: psia(:), vpotg(:), psib(:), psic(:), c2a(:), c2b(:)
  REAL(dp),    INTENT(INOUT) :: vpotr(:), fion(:,:,:), deeq_fnl_hfx(:,:,:)
  REAL(dp),    INTENT(IN)    :: f(:)
  INTEGER,     INTENT(IN)    :: ia, ib
 
  REAL(dp), PARAMETER :: ef = 2.0_dp
 
  COMPLEX(dp), POINTER, SAVE :: work(:) => NULL()
 
  IF (.NOT. ASSOCIATED(work)) ALLOCATE(work(max_fft))
  work          = (0.0_dp, 0.0_dp)
  ehfx_nothresh = 0.0_dp
 
  CALL hfx_get_pair_density(psia, psib, work, a_stored_in_real, &
       b_stored_in_real=b_stored_in_real)
  CALL fft_forward(work)
  CALL hfxaa_ab_get_ehfx(work, vpotg, pf, ef, ehfx_nothresh, ia, ib)
  ehfx = ehfx_nothresh
  CALL hfx_set_vpotg(work, vpotg)
  CALL fft_backward(work)
  CALL hfx_set_vpotr(work, vpotr)
  CALL hfx_get_potential(psia, psib, work, vpotr, a_stored_in_real, &
       b_stored_in_real=b_stored_in_real)
  !CALL fft_forward(work)
  CALL fft_forward(work,.TRUE.)
  CALL hfx_get_dorb(work, c2b, dorb_2=c2a)
 
  END SUBROUTINE hfxab_new
 
  ! ==================================================================
  SUBROUTINE hfxab2_new(ehfx_1, ehfx_2, ehfx_nothresh_1, ehfx_nothresh_2, &
       pf1, pf2, psia, a_stored_in_real, psib, vpotg, vpotr, psic, c2a, c2b1, c2b2, &
       ia, ib1, ib2, f, deeq_fnl_hfx, fion, tfor)
  ! ------------------------------------------------------------------
  USE cell_types, ONLY: nnr1
  USE fft_maps, ONLY: max_fft
  USE fft_interface
  IMPLICIT NONE
 
  REAL(dp),    INTENT(OUT)   :: ehfx_1, ehfx_2, ehfx_nothresh_1, ehfx_nothresh_2
  REAL(dp),    INTENT(IN)    :: pf1, pf2
  COMPLEX(dp), INTENT(INOUT) :: psia(:), psib(:), vpotg(:,:), psic(:), &
                                 c2a(:), c2b1(:), c2b2(:)
  LOGICAL,     INTENT(IN)    :: a_stored_in_real, tfor
  INTEGER,     INTENT(IN)    :: ia, ib1, ib2
  REAL(dp),    INTENT(INOUT) :: vpotr(:,:), fion(:,:,:), deeq_fnl_hfx(:,:,:)
  REAL(dp),    INTENT(IN)    :: f(:)
 
  LOGICAL, PARAMETER :: b_stored_in_real_1 = .TRUE.
  LOGICAL, PARAMETER :: b_stored_in_real_2 = .FALSE.
 
  LOGICAL :: too_small_int_1, too_small_int_2, newd_done
 
  COMPLEX(dp), POINTER, SAVE :: work(:) => NULL()
 
  IF (.NOT. ASSOCIATED(work)) ALLOCATE(work(max_fft))
  work            = (0.0_dp, 0.0_dp)
  ehfx_nothresh_1 = 0.0_dp
  ehfx_nothresh_2 = 0.0_dp
  too_small_int_1 = .FALSE.
  too_small_int_2 = .FALSE.
  newd_done       = .FALSE.
 
  CALL hfx_get_pair_density(psia, psib, work, a_stored_in_real)
  CALL fft_forward(work)
  CALL hfxab2_get_ehfx(work, vpotg, pf1, pf2, ehfx_nothresh_1, ehfx_nothresh_2, ia, ib1, ib2)
 
  too_small_int_1 = check_int(ehfx_nothresh_1)
  too_small_int_2 = check_int(ehfx_nothresh_2)
 
  IF (too_small_int_1 .AND. too_small_int_2) THEN
    ehfx_1 = 0.0_dp
    ehfx_2 = 0.0_dp
  ELSE
    CALL hfx_set_vpotg(work, vpotg(:,1), vpotg_2=vpotg(:,2))
    CALL fft_backward(work)
    CALL hfx_set_vpotr(work, vpotr(:,1), vpotr_2=vpotr(:,2))
 
    IF (too_small_int_1) THEN
      ehfx_1 = 0.0_dp
    ELSE
      ehfx_1 = ehfx_nothresh_1
      CALL hfx_get_potential(psia, psib, work, vpotr(:,1), a_stored_in_real, &
           b_stored_in_real=b_stored_in_real_1)
      !CALL fft_forward(work)
      CALL fft_forward(work,.TRUE.)
      CALL hfx_get_dorb(work, c2b1, dorb_2=c2a)
    ENDIF
 
    IF (too_small_int_2) THEN
      ehfx_2 = 0.0_dp
    ELSE
      ehfx_2 = ehfx_nothresh_2
      CALL hfx_get_potential(psia, psib, work, vpotr(:,2), a_stored_in_real, &
           b_stored_in_real=b_stored_in_real_2)
      !CALL fft_forward(work)
      CALL fft_forward(work,.TRUE.)
      CALL hfx_get_dorb(work, c2b2, dorb_2=c2a)
    ENDIF
  ENDIF
 
  END SUBROUTINE hfxab2_new
 
  ! ==================================================================
  SUBROUTINE hfx_get_pair_density(psia, psib, psic, a_stored_in_real, b_stored_in_real)
  ! ------------------------------------------------------------------
  USE kinds
  USE cell_types, ONLY: nnr1, CELL_VOLUME
  USE electronic_state, ONLY: open_shell
  USE constants
  USE mympi
  IMPLICIT NONE
 
  COMPLEX(dp), DIMENSION(:), INTENT(in)    :: psia, psib
  COMPLEX(dp), DIMENSION(:), INTENT(inout) :: psic
  LOGICAL,                   INTENT(in)    :: a_stored_in_real
  LOGICAL,                   INTENT(in), OPTIONAL :: b_stored_in_real
 
  INTEGER :: ir
 
  IF (a_stored_in_real) THEN
    IF (PRESENT(b_stored_in_real)) THEN
      IF (b_stored_in_real) THEN
        DO ir = 1, nnr1
          psic(ir) = REAL(psia(ir)) * REAL(psib(ir))
        ENDDO
      ELSE
        DO ir = 1, nnr1
          psic(ir) = REAL(psia(ir)) * AIMAG(psib(ir))
        ENDDO
      ENDIF
    ELSE
      DO ir = 1, nnr1
        psic(ir) = REAL(psia(ir)) * psib(ir)
      ENDDO
    ENDIF
  ELSE
    IF (PRESENT(b_stored_in_real)) THEN
      IF (b_stored_in_real) THEN
        DO ir = 1, nnr1
          psic(ir) = AIMAG(psia(ir)) * REAL(psib(ir))
        ENDDO
      ELSE
        DO ir = 1, nnr1
          psic(ir) = AIMAG(psia(ir)) * AIMAG(psib(ir))
        ENDDO
      ENDIF
    ELSE
      DO ir = 1, nnr1
        psic(ir) = AIMAG(psia(ir)) * psib(ir)
      ENDDO
    ENDIF
  ENDIF
  CALL dscal(2*nnr1, 1.0_dp/cell_volume, psic, 1)
 
  END SUBROUTINE hfx_get_pair_density
 
  ! ==================================================================
  SUBROUTINE hfx_build_coulomb_kernel()
  ! ------------------------------------------------------------------
  USE cell_types, ONLY: g0_stat, ngrho_l, hg, twopibya2, cell_volume, cutoff
  USE constants
  USE mympi, ONLY: MPI_GlobSumR2s
  IMPLICIT NONE
 
  INTEGER  :: ig, ig1
  REAL(dp) :: aa, alpha, div, g2
 
  IF (hfx_kernel_ready) RETURN   ! already built – nothing to do
 
  IF (ALLOCATED(hfx_scgx)) DEALLOCATE(hfx_scgx)
  ALLOCATE(hfx_scgx(ngrho_l))
 
  ! fourpi / G^2  for all G != 0
  ig1 = 1
  IF (g0_stat) ig1 = 2
  DO ig = ig1, ngrho_l
    g2           = twopibya2 * hg(ig)
    hfx_scgx(ig) = CMPLX(fourpi / g2, 0.0_dp, kind=dp)
  ENDDO
 
  ! Analytic G=0 correction (Carrier et al.)
  alpha = 10.0_dp * twopibya2 / cutoff%pw
  div   = 0.0_dp
  DO ig = 1, ngrho_l
    IF (hg(ig) > 1.0e-8_dp) THEN
      div = div + EXP(-alpha * hg(ig)) / hg(ig)
    ELSE
      div = div - alpha
    ENDIF
  ENDDO
  CALL MPI_GlobSumR2s(div)          ! one collective – only call in the run
  div   = 2.0_dp * div + alpha
  alpha = alpha / twopibya2
  div   = div * 2.0_dp * fourpi / twopibya2
  aa    = 1.0_dp / SQRT(alpha * 0.25_dp * fourpi)
  div   = div - 2.0_dp * cell_volume * aa
  IF (g0_stat) hfx_scgx(1) = CMPLX(-0.5_dp * div, 0.0_dp, kind=dp)
 
  hfx_kernel_ready = .TRUE.
  ! In hfx_build_coulomb_kernel, after building:
  END SUBROUTINE hfx_build_coulomb_kernel

  ! Mark the Gamma Coulomb kernel as old. The next exchange evaluation rebuilds it.
  SUBROUTINE hfx_kernel_reset()
    hfx_kernel_ready = .FALSE.
  END SUBROUTINE hfx_kernel_reset

  !==========================================================================
  ! hfx_copy_scgx
  !--------------------------------------------------------------------------
  ! Purpose: copy the Gamma Coulomb kernel for the K6-a comparison.
  !   Builds hfx_scgx if this run has not built it yet. Does not change it.
  ! Equation: vreal(ig) = real part of hfx_scgx(ig). Spec Appendix B.
  ! Arguments:
  !   n            intent(in)   must equal ngrho_l
  !   vreal(n)     intent(out)  real part of the kernel, same order as hg
  ! Parallelisation: each rank copies its local half-sphere. No MPI.
  ! Spec section: D4, Appendix B, K6-a.
  !==========================================================================
  SUBROUTINE hfx_copy_scgx(n, vreal)
    USE cell_types, ONLY: ngrho_l
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(OUT) :: vreal(n)
    INTEGER :: ig

    IF (n /= ngrho_l) THEN
      WRITE(6, '(A)') 'hfx_copy_scgx: n differs from ngrho_l'
      STOP
    END IF
    CALL hfx_build_coulomb_kernel()
    DO ig = 1, n
      vreal(ig) = REAL(hfx_scgx(ig), KIND=dp)
    END DO
  END SUBROUTINE hfx_copy_scgx
 
  ! ==================================================================
  SUBROUTINE hfxaa_ab_get_ehfx(psic, vpotg, pf, ef, ehfx_nothresh, ia, ib)
  ! ------------------------------------------------------------------
  USE cell_types, ONLY: g0_stat, ngrho_l
  USE fft_maps, ONLY: map_grid1d_p, max_fft
  USE constants
  USE fft_interface
  IMPLICIT NONE
 
  COMPLEX(dp), DIMENSION(:), INTENT(in)    :: psic
  COMPLEX(dp), DIMENSION(:), INTENT(inout) :: vpotg
  REAL(dp),                  INTENT(inout) :: ehfx_nothresh
  REAL(dp),                  INTENT(in)    :: pf, ef
  INTEGER,                   INTENT(IN)    :: ia, ib
 
  INTEGER     :: ig
  REAL(dp)    :: ef_2
  COMPLEX(dp) :: fp, geq0_vpotg
  ! Ensure kernel is ready (no-op after first call)
  CALL hfx_build_coulomb_kernel()
 
  ef_2  = ef + ef
  vpotg = CMPLX(0.0_dp, 0.0_dp)
  IF (g0_stat) geq0_vpotg = vpotg(1)
 
  DO ig = 1, ngrho_l
    fp            = psic(map_grid1d_p(ig)) + vpotg(ig)
    vpotg(ig)     = -pf * hfx_scgx(ig) * fp
    ehfx_nothresh = ehfx_nothresh + REAL(vpotg(ig) * CONJG(fp))
  ENDDO
  ehfx_nothresh = ehfx_nothresh * ef_2
 
  IF (g0_stat) ehfx_nothresh = ehfx_nothresh &
       - ef * REAL(vpotg(1) * CONJG(psic(map_grid1d_p(1)) + geq0_vpotg))

  CALL hfx_x_add_pair(psic, pf, ef)
 
  END SUBROUTINE hfxaa_ab_get_ehfx
 
  ! ==================================================================
  SUBROUTINE hfxab2_get_ehfx(psic, vpotg, pf1, pf2, &
       ehfx_nothresh_1, ehfx_nothresh_2, ia, ib1, ib2)
  ! ------------------------------------------------------------------
  USE cell_types, ONLY: g0_stat, ngrho_l
  USE fft_maps, ONLY: map_grid1d_p, map_grid1d_m
  USE constants
  IMPLICIT NONE
 
  COMPLEX(dp), DIMENSION(:),   INTENT(in)    :: psic
  COMPLEX(dp), DIMENSION(:,:), INTENT(inout) :: vpotg
  REAL(dp),                    INTENT(inout) :: ehfx_nothresh_1, ehfx_nothresh_2
  REAL(dp),                    INTENT(in)    :: pf1, pf2
  INTEGER,                     INTENT(IN)    :: ia, ib1, ib2
 
  INTEGER     :: ig
  COMPLEX(dp) :: fp, fm, geq0_vpotg1, geq0_vpotg2, vp1, vp2
 
  ! Ensure kernel is ready (no-op after first call)
  CALL hfx_build_coulomb_kernel()
 
  vpotg(:,:) = CMPLX(0.0_dp, 0.0_dp)
  IF (g0_stat) THEN
    geq0_vpotg1 = vpotg(1,1)
    geq0_vpotg2 = vpotg(1,2)
  ENDIF
 
  DO ig = 1, ngrho_l
    fp  = psic(map_grid1d_p(ig)) + psic(map_grid1d_m(ig))
    fm  = psic(map_grid1d_p(ig)) - psic(map_grid1d_m(ig))
    vp1 = vpotg(ig,1)
    vp2 = vpotg(ig,2)
    vpotg(ig,1) = -pf1 * hfx_scgx(ig) * (0.5_dp*CMPLX( REAL(fp),  AIMAG(fm), kind=dp) + vp1)
    vpotg(ig,2) = -pf2 * hfx_scgx(ig) * (0.5_dp*CMPLX(AIMAG(fp), -REAL(fm),  kind=dp) + vp2)
    ehfx_nothresh_1 = ehfx_nothresh_1 + &
         2.0_dp*REAL(vpotg(ig,1)*(CMPLX( REAL(fp),-AIMAG(fm),kind=dp)+CONJG(vp1)*2.0_dp))
    ehfx_nothresh_2 = ehfx_nothresh_2 + &
         2.0_dp*REAL(vpotg(ig,2)*(CMPLX(AIMAG(fp), REAL(fm), kind=dp)+CONJG(vp2)*2.0_dp))
  ENDDO
 
  IF (g0_stat) THEN
    fp = psic(map_grid1d_p(1)) + psic(map_grid1d_m(1)) + geq0_vpotg1
    fm = psic(map_grid1d_p(1)) - psic(map_grid1d_m(1)) + geq0_vpotg2
    ehfx_nothresh_1 = ehfx_nothresh_1 - REAL(vpotg(1,1)*CMPLX( REAL(fp),-AIMAG(fm),kind=dp))
    ehfx_nothresh_2 = ehfx_nothresh_2 - REAL(vpotg(1,2)*CMPLX(AIMAG(fp), REAL(fm), kind=dp))
  ENDIF

  CALL hfx_x_add_pair2(psic, pf1, pf2)
 
  END SUBROUTINE hfxab2_get_ehfx
 
  ! ==================================================================
  SUBROUTINE hfx_set_vpotg(psic, vpotg, vpotg_2)
  ! ==================================================================
  USE cell_types, ONLY: g0_stat, ngrho_l
  USE fft_maps, ONLY: map_grid1d_p, map_grid1d_m
  USE constants
  IMPLICIT NONE
 
  COMPLEX(dp), DIMENSION(:),           INTENT(inout) :: psic, vpotg
  COMPLEX(dp), DIMENSION(:), OPTIONAL, INTENT(inout) :: vpotg_2
  INTEGER :: ig
 
  psic = (0.0_dp, 0.0_dp)
  IF (PRESENT(vpotg_2)) THEN
    DO ig = 1, ngrho_l
      psic(map_grid1d_p(ig)) = vpotg(ig) + uimag*vpotg_2(ig)
      psic(map_grid1d_m(ig)) = CONJG(vpotg(ig)) + uimag*CONJG(vpotg_2(ig))
    ENDDO
    IF (g0_stat) psic(map_grid1d_p(1)) = vpotg(1) + uimag*vpotg_2(1)
  ELSE
    DO ig = 1, ngrho_l
      psic(map_grid1d_p(ig)) = vpotg(ig)
      psic(map_grid1d_m(ig)) = CONJG(vpotg(ig))
    ENDDO
    IF (g0_stat) psic(map_grid1d_p(1)) = vpotg(1)
  ENDIF
 
  END SUBROUTINE hfx_set_vpotg
 
  ! ==================================================================
  SUBROUTINE hfx_set_vpotr(psic, vpotr, vpotr_2)
  ! ==================================================================
  USE cell_types, ONLY: nnr1
  USE constants
  IMPLICIT NONE
 
  COMPLEX(dp), DIMENSION(:),           INTENT(in)    :: psic
  REAL(dp),    DIMENSION(:),           INTENT(inout) :: vpotr
  REAL(dp),    DIMENSION(:), OPTIONAL, INTENT(inout) :: vpotr_2
  INTEGER :: ir
 
  IF (PRESENT(vpotr_2)) THEN
    DO ir = 1, nnr1
      vpotr(ir)   = REAL (psic(ir))
      vpotr_2(ir) = AIMAG(psic(ir))
    ENDDO
  ELSE
    DO ir = 1, nnr1
      vpotr(ir) = REAL(psic(ir))
    ENDDO
  ENDIF
  END SUBROUTINE hfx_set_vpotr
 
  ! ==================================================================
  SUBROUTINE hfx_get_potential(psia, psib, psic, vpotr, a_stored_in_real, b_stored_in_real)
  ! ==================================================================
  USE cell_types, ONLY: nnr1
  USE constants
  IMPLICIT NONE
 
  COMPLEX(dp), DIMENSION(:), INTENT(in)    :: psia, psib
  COMPLEX(dp), DIMENSION(:), INTENT(inout) :: psic
  REAL(dp),    DIMENSION(:), INTENT(in)    :: vpotr
  LOGICAL,                   INTENT(in)    :: a_stored_in_real
  LOGICAL,                   INTENT(in), OPTIONAL :: b_stored_in_real
  INTEGER :: ir
 
  IF (a_stored_in_real) THEN
    IF (PRESENT(b_stored_in_real)) THEN
      IF (b_stored_in_real) THEN
        DO ir = 1, nnr1
          psic(ir) = vpotr(ir) * (REAL(psia(ir)) + uimag*REAL(psib(ir)))
        ENDDO
      ELSE
        DO ir = 1, nnr1
          psic(ir) = vpotr(ir) * (REAL(psia(ir)) + uimag*AIMAG(psib(ir)))
        ENDDO
      ENDIF
    ELSE
      DO ir = 1, nnr1
        psic(ir) = vpotr(ir) * REAL(psia(ir))
      ENDDO
    ENDIF
  ELSE
    IF (PRESENT(b_stored_in_real)) THEN
      IF (b_stored_in_real) THEN
        DO ir = 1, nnr1
          psic(ir) = vpotr(ir) * (AIMAG(psia(ir)) + uimag*REAL(psib(ir)))
        ENDDO
      ELSE
        DO ir = 1, nnr1
          psic(ir) = vpotr(ir) * (AIMAG(psia(ir)) + uimag*AIMAG(psib(ir)))
        ENDDO
      ENDIF
    ELSE
      DO ir = 1, nnr1
        psic(ir) = vpotr(ir) * AIMAG(psia(ir))
      ENDDO
    ENDIF
  ENDIF
  END SUBROUTINE hfx_get_potential
 
  ! ==================================================================
  SUBROUTINE hfx_get_dorb(psic, dorb, dorb_2)
  ! ==================================================================
  USE cell_types, ONLY: ngpw_l
  USE fft_maps, ONLY: map_grid1d_p_pw, map_grid1d_m_pw
  USE constants
  IMPLICIT NONE
 
  COMPLEX(dp), DIMENSION(:),           INTENT(in)    :: psic
  COMPLEX(dp), DIMENSION(:),           INTENT(inout) :: dorb
  COMPLEX(dp), DIMENSION(:), OPTIONAL, INTENT(inout) :: dorb_2
  COMPLEX(dp) :: fp, fm
  INTEGER     :: ig
 
  IF (PRESENT(dorb_2)) THEN
    DO ig = 1, ngpw_l
      fp      = psic(map_grid1d_p_pw(ig)) + psic(map_grid1d_m_pw(ig))
      fm      = psic(map_grid1d_p_pw(ig)) - psic(map_grid1d_m_pw(ig))
      dorb(ig)   = dorb(ig)   - CMPLX( REAL(fp),  AIMAG(fm), kind=dp)
      dorb_2(ig) = dorb_2(ig) - CMPLX(AIMAG(fp), -REAL(fm),  kind=dp)
    ENDDO
  ELSE
    DO ig = 1, ngpw_l
      fp    = psic(map_grid1d_p_pw(ig)) + psic(map_grid1d_m_pw(ig))
      fm    = psic(map_grid1d_p_pw(ig)) - psic(map_grid1d_m_pw(ig))
      dorb(ig) = dorb(ig) - CMPLX(REAL(fp), AIMAG(fm), kind=dp)
    ENDDO
  ENDIF
 
  END SUBROUTINE hfx_get_dorb
 
  ! ==================================================================
  !LOGICAL FUNCTION check_int(ehfx_nothresh) RESULT(too_small_int)
  ! ==================================================================
  !USE mympi
  !IMPLICIT NONE
 
 ! REAL(dp), INTENT(in) :: ehfx_nothresh
 ! REAL(dp)             :: ehfx_sum
 
  !ehfx_sum = ehfx_nothresh
  !CALL MPI_GlobSumR2s(ehfx_sum)
  !too_small_int = ABS(ehfx_sum) < 0.0_dp
 
  !END FUNCTION check_int
  LOGICAL FUNCTION check_int(ehfx_nothresh) RESULT(too_small_int)
  USE mympi
  IMPLICIT NONE

  REAL(dp), INTENT(in) :: ehfx_nothresh
  REAL(dp)             :: ehfx_sum
  REAL(dp)             :: t0, t1
  INTEGER, SAVE        :: call_count = 0
  REAL(dp), SAVE       :: total_time = 0.0_dp

  call_count = call_count + 1
  CALL CPU_TIME(t0)

  ehfx_sum = ehfx_nothresh
  CALL MPI_GlobSumR2s(ehfx_sum)
  too_small_int = ABS(ehfx_sum) < 0.0_dp

  CALL CPU_TIME(t1)
  total_time = total_time + (t1 - t0)

!IF (MOD(call_count, 50) == 0) THEN
!  WRITE(6,'(A,I8,A,F12.6,A)') 'CHECK_INT_DEBUG: calls=', call_count, &
!       ' cumulative_time=', total_time, ' sec'
!END IF

END FUNCTION check_int 
  ! ==================================================================
  SUBROUTINE add_wfn(m, n, alpha, x, y)
  ! ==================================================================
  INTEGER     :: m, n
  COMPLEX(dp) :: alpha
  COMPLEX(dp) :: x(:,:)
  complex(dp), intent(inout) :: y(:,:)
 
  COMPLEX(dp), PARAMETER :: zone = (1.0_dp, 0.0_dp)
  INTEGER :: i, j
 
  IF (alpha .NE. zone) THEN
    DO j = 1, n
      DO i = 1, m
        y(i,j) = y(i,j) + alpha * x(i,j)
      ENDDO
    ENDDO
  ELSE
    DO j = 1, n
      DO i = 1, m
        y(i,j) = y(i,j) + x(i,j)
      ENDDO
    ENDDO
  ENDIF
 RETURN
  END SUBROUTINE add_wfn

  ! Zero the Gamma exchange weight X(G) before a stress evaluation.
  SUBROUTINE hfx_x_gamma_zero()
    USE cell_types, ONLY: ngrho_l
    IMPLICIT NONE
    IF (ALLOCATED(hfx_xgamma)) THEN
      IF (SIZE(hfx_xgamma) /= ngrho_l) DEALLOCATE(hfx_xgamma)
    END IF
    IF (.NOT. ALLOCATED(hfx_xgamma)) ALLOCATE(hfx_xgamma(ngrho_l))
    hfx_xgamma = 0.0_dp
  END SUBROUTINE hfx_x_gamma_zero

  ! Add one unpacked pair to X. ef is 1 on the diagonal and 2 otherwise,
  ! the same factor hfxaa_ab_get_ehfx multiplies into the pair energy.
  ! The pair density in psic already contains 1/Omega. The energy later
  ! multiplies by Omega, so X is multiplied by Omega in hfx_x_gamma_take.
  SUBROUTINE hfx_x_add_pair(psic, pf, ef)
    USE cell_opt_types, ONLY: want_stress
    USE cell_types, ONLY: g0_stat, ngrho_l
    USE fft_maps, ONLY: map_grid1d_p
    IMPLICIT NONE
    COMPLEX(dp), INTENT(IN) :: psic(:)
    REAL(dp), INTENT(IN) :: pf, ef
    INTEGER :: ig
    REAL(dp) :: fac, rho2
    COMPLEX(dp) :: fp

    IF (.NOT. want_stress) RETURN
    IF (.NOT. ALLOCATED(hfx_xgamma)) CALL hfx_x_gamma_zero()
    DO ig = 1, ngrho_l
      fp = psic(map_grid1d_p(ig))
      rho2 = REAL(fp * CONJG(fp), dp)
      fac = ef + ef
      IF (g0_stat .AND. ig == 1) fac = ef
      hfx_xgamma(ig) = hfx_xgamma(ig) - fac * pf * rho2
    END DO
  END SUBROUTINE hfx_x_add_pair

  ! Same weight for the two packed pairs of hfxab2_get_ehfx.
  ! The unpacking is the one that routine uses for the pair energy.
  SUBROUTINE hfx_x_add_pair2(psic, pf1, pf2)
    USE cell_opt_types, ONLY: want_stress
    USE cell_types, ONLY: g0_stat, ngrho_l
    USE fft_maps, ONLY: map_grid1d_p, map_grid1d_m
    IMPLICIT NONE
    COMPLEX(dp), INTENT(IN) :: psic(:)
    REAL(dp), INTENT(IN) :: pf1, pf2
    INTEGER :: ig
    REAL(dp) :: fac, rho2_1, rho2_2
    COMPLEX(dp) :: fp, fm, f1, f2

    IF (.NOT. want_stress) RETURN
    IF (.NOT. ALLOCATED(hfx_xgamma)) CALL hfx_x_gamma_zero()
    DO ig = 1, ngrho_l
      fp = psic(map_grid1d_p(ig)) + psic(map_grid1d_m(ig))
      fm = psic(map_grid1d_p(ig)) - psic(map_grid1d_m(ig))
      f1 = 0.5_dp * CMPLX(REAL(fp), AIMAG(fm), kind=dp)
      f2 = 0.5_dp * CMPLX(AIMAG(fp), -REAL(fm), kind=dp)
      rho2_1 = REAL(f1 * CONJG(f1), dp)
      rho2_2 = REAL(f2 * CONJG(f2), dp)
      ! hfxab2 counts both (i,j) and (j,i): factor 4 on G /= 0 and 2 on G = 0.
      fac = 4.0_dp
      IF (g0_stat .AND. ig == 1) fac = 2.0_dp
      hfx_xgamma(ig) = hfx_xgamma(ig) - fac * (pf1 * rho2_1 + pf2 * rho2_2)
    END DO
  END SUBROUTINE hfx_x_add_pair2

  ! Reduced X(G), multiplied by Omega. Pairs are split across CP groups,
  ! so the pair sum runs on cp_inter_grp. The G list stays local.
  SUBROUTINE hfx_x_gamma_take(xout)
    USE cell_types, ONLY: cell_volume, ngrho_l
    USE mympi, ONLY: MPI_GlobSumR2On
    USE parallel_env, ONLY: cp_inter_grp, n_cp_grps
    IMPLICIT NONE
    REAL(dp), INTENT(OUT) :: xout(ngrho_l)

    IF (.NOT. ALLOCATED(hfx_xgamma)) CALL hfx_x_gamma_zero()
    xout = hfx_xgamma
    IF (n_cp_grps > 1) CALL MPI_GlobSumR2On(xout, ngrho_l, cp_inter_grp)
    xout = xout * cell_volume
  END SUBROUTINE hfx_x_gamma_take
 
END MODULE total_energy
