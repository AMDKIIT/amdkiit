MODULE xc
  USE timers   ! timing report (tm_start/tm_stop); no effect on results

  CONTAINS
  SUBROUTINE cal_vpot_ex
  USE cell_types, ONLY: cell_volume, nnr1, ngrho_l, ngrho, nrgrids, twopibya, gvec
  USE fft_maps, ONLY: max_fft, map_grid1d_p, map_grid1d_m
  USE electronic_state, ONLY: nspin_den, etxc, rho, is_lsd_but_not, func_string, scale, v_pot
  USE cell_opt_types, ONLY: want_stress, xc_grad_stress, xc_vrho
  USE ions_types, ONLY: any_nlcc
  USE nlcc, ONLY: rho_c_r, vxc_r
  USE parallel_env, ONLY: ionode
  USE constants
  USE gvectors
  USE kinds
  USE fft_interface
  use xc_f03_lib_m
  use mympi
  IMPLICIT NONE
  TYPE(xc_f03_func_t) :: xc_func
  TYPE(xc_f03_func_info_t) :: xc_info
  real(8) :: GRAD(nnr1,nspin_den*4)
  integer :: i, vmajor, vminor, vmicro, func_id
  INTEGER ir,ig,nr1,nr2,nr3,n_func,ilsd
  REAL(kind=dp)vfac3,vfac2,vfac
  REAL(kind=dp)vxc,sxc
  REAL(kind=dp), DIMENSION(3)               :: sigma_, vsigma_
  REAL(kind=dp)::vsigma(max_fft)
  REAL(kind=dp), DIMENSION(:,:), POINTER ::vpot_tot,vsigma_tot
  REAL(kind=dp) sc,scle, smoo,dsmoo,rhoa,rhob,rho_tmp, sx, texp, v1_, v1a_, v1b_, v1c, v1ca, v1cb, v1x, v2x, v2c, v2_,sgcx,sgcc
  REAL(kind=dp) v1xa, v1xb, v2a_, v2ab_, v2b_, v2ca, v2cab, v2cb,  v2xa, v2xab, v2xb
  COMPLEX(KIND=dp), DIMENSION(:), POINTER :: scr_v,scr_vtmp
  COMPLEX(KIND=dp), DIMENSION(:), POINTER :: WORK,vpotg,vpotrb,vpotr
  REAL(kind=dp), DIMENSION(:), allocatable::EX,ro
  REAL(kind=dp), DIMENSION(2):: vpot
  REAL(kind=dp):: vpot_(nnr1)
  COMPLEX(KIND=DP) :: fa, fb, vg1, vg2
  REAL(kind=dp)vtmp(nnr1),vtmpb(nnr1),vtmpab(nnr1)
  REAL(kind=DP)fact,fact2,fact3
  integer*8 nn
  REAL(kind=dp), ALLOCATABLE :: rho_nlcc_save(:,:), vpot_nlcc_save(:,:)
  REAL(kind=dp), ALLOCATABLE :: rho_v_save(:,:), v_before(:,:)
  REAL(kind=dp) :: q_spin1, q_spin2, q_val, q_core, dV
  LOGICAL, SAVE :: nlcc_reported = .FALSE.

  ! New arrays to split exchange/correlation
  REAL(kind=dp) :: ex_tot(max_fft,3)          ! per functional index ir
  REAL(kind=dp) :: ex_ex(max_fft), ex_corr(max_fft)
  REAL(kind=dp) :: vpot_ex(max_fft,2), vpot_corr(max_fft,2)
  REAL(kind=dp) :: vsigma_ex(max_fft,3), vsigma_corr(max_fft,3)

  CALL tm_start(TM_VPOT_XC)   ! timing
  ALLOCATE(WORK(MAX_FFT),vpotg(ngrho_l))
  ALLOCATE(scr_v(MAX_FFT),scr_vtmp(ngrho),vpotr(MAX_FFT),vpotrb(MAX_FFT))

  !scle=1.0_dp

  sgcx=0.0_dp
  sgcc=0.0_dp
  etxc=0.0_dp
  IF (want_stress) THEN
    xc_grad_stress = 0.0_dp
    xc_vrho = 0.0_dp
    ALLOCATE(rho_v_save(nnr1, nspin_den), v_before(nnr1, nspin_den))
    v_before(1:nnr1, 1:nspin_den) = v_pot(1:nnr1, 1:nspin_den)
    IF (nspin_den == 1) THEN
      rho_v_save(1:nnr1, 1) = rho(1:nnr1, 1)
    ELSE
      rho_v_save(1:nnr1, 2) = rho(1:nnr1, 2)
      rho_v_save(1:nnr1, 1) = rho(1:nnr1, 1) - rho(1:nnr1, 2)
    END IF
  END IF

  IF (any_nlcc) THEN
    IF (.NOT. ALLOCATED(rho_c_r)) THEN
      WRITE(*,*) 'NLCC: rho_c(r) is not built before cal_vpot_ex'
      STOP
    END IF
    ALLOCATE(vpot_nlcc_save(nnr1, nspin_den))
    vpot_nlcc_save = v_pot(1:nnr1, 1:nspin_den)
  END IF

!============================================================
  if(nspin_den==2) then
    DO ir=1,nnr1
      rho(ir,1)=rho(ir,1)-rho(ir,2)
    ENDDO
  endif
  ! Core charge is added after the spin split and removed before exit,
  ! so rho on exit is the valence density this routine leaves today.
  IF (any_nlcc) THEN
    ALLOCATE(rho_nlcc_save(nnr1, nspin_den))
    rho_nlcc_save = rho(1:nnr1, 1:nspin_den)
    IF (nspin_den == 1) THEN
      DO ir = 1, nnr1
        rho(ir,1) = rho(ir,1) + rho_c_r(ir)
      END DO
    ELSE IF (nspin_den == 2) THEN
      DO ir = 1, nnr1
        rho(ir,1) = rho(ir,1) + 0.5_dp * rho_c_r(ir)
        rho(ir,2) = rho(ir,2) + 0.5_dp * rho_c_r(ir)
      END DO
    END IF
  END IF
!============================================================
  CALL grad_cal(rho(:,1),grad(:,1))
  if(nspin_den==2)CALL grad_cal(rho(:,2),grad(:,5))
  fact = 1.0_dp
  fact2 = 1.0_dp
  fact3 = 2.0_dp
  IF( is_lsd_but_not ) THEN
    fact =0.5_dp
    fact2 = 0.25_dp
    fact3 = 1.0_dp
  ENDIF

  ! Initialize new arrays
  ex_tot      = 0.0_dp
  ex_ex       = 0.0_dp
  ex_corr     = 0.0_dp
  vpot_ex     = 0.0_dp
  vpot_corr   = 0.0_dp
  vsigma_ex   = 0.0_dp
  vsigma_corr = 0.0_dp

  IF(nspin_den.EQ.1)THEN
!======================================================================
! nspin_den = 1: spin-unpolarized, split EXCHANGE and CORRELATION by ir
!======================================================================
    allocate(ex(max_fft),ro(max_fft),vsigma_tot(max_fft,3),vpot_tot(max_fft,3))
    do i = 1, nnr1
      ro(i) = rho(i,nspin_den)
    end do
    ex         = 0.0_dp
    vpot_      = 0.0_dp
    vpot_tot   = 0.0_dp
    vsigma     = 0.0_dp
    vsigma_tot = 0.0_dp
    DO ir = 1,3
      IF(func_string(ir).ne.'NONE')then
        func_id = xc_f03_functional_get_number ( func_string(ir) )
        call xc_f03_func_init(xc_func, func_id, XC_UNPOLARIZED)
        xc_info = xc_f03_func_get_info(xc_func)
        select case (xc_f03_func_info_get_family(xc_info))
        case(XC_FAMILY_LDA)
          call xc_f03_lda_exc_vxc(xc_func,nnr1, ro(1), ex(1),vpot_(1))
        case(XC_FAMILY_GGA, XC_FAMILY_HYB_GGA)
          call xc_f03_gga_exc_vxc(xc_func, nnr1, ro(1), grad(1,1), ex(1),vpot_(1),vsigma(1))
          vsigma_tot(:,ir) = vsigma_tot(:,ir) + scale(ir) * vsigma(:) *2.0_dp
        case default
          write(6,'(2A)') 'ERROR: cal_vpot_ex: functional family not supported: ', trim(func_string(ir))
          stop 1
        end select
        CALL xc_f03_func_end(xc_func)
        do i = 1, nnr1
          ex_tot(i,ir)   = ex_tot(i,ir)   + scale(ir)* ex(i) * ro(i)
          vpot_tot(i,ir) = vpot_tot(i,ir) + scale(ir)*vpot_(i)
        end do
      ENDIF
    END DO

    DO i = 1,nnr1
      rho_tmp = MAX(rho(i,nspin_den),0.0_dp)
      IF (rho_tmp.GT.0.1_dp*gc_cutoff) THEN
        IF (rho_tmp.GT.4.0_dp*gc_cutoff) THEN
          smoo  = 1.0_dp
          dsmoo = 0.0_dp
        ELSE
          texp  = EXP(3.0_dp*(1.0_dp-rho_tmp/gc_cutoff))
          smoo  = 1.0_dp/(1.0_dp+texp)
          dsmoo = 3.0_dp/gc_cutoff * texp*smoo*smoo
        ENDIF

        ! ir=1 -> exchange, ir=2 -> correlation, ir=3 -> combined XC
        ! (bundled hybrid/LDA-XC functionals such as XC_LDA_XC_TETER93
        !  or XC_HYB_GGA_XC_PBEH are read into slot 3 by yamlread.f90;
        !  their contribution must be folded into the exchange channel
        !  here, since slots 1/2 and slot 3 are populated mutually
        !  exclusively in practice and only the sum sx+sc is used
        !  downstream)
        sx  = ex_tot(i,1)   + ex_tot(i,3)
        sc  = ex_tot(i,2)

        v1x = vpot_tot(i,1) + vpot_tot(i,3)
        v1c = vpot_tot(i,2)

        v2x = vsigma_tot(i,1) + vsigma_tot(i,3)
        v2c = vsigma_tot(i,2)

        sgcx  = sgcx + smoo*sx
        sgcc  = sgcc + smoo*sc
        v1_   = dsmoo*(sx+sc) + smoo*(v1x+v1c)
        v2_   = smoo*(v2x+v2c)
      ELSE
        v1_   = 0.0_dp
        v2_   = 0.0_dp
      ENDIF
      vtmp(i) = v2_
      vpotr(i)= v1_
    ENDDO
    IF (want_stress) THEN
      DO i = 1, nnr1
        DO ig = 1, 3
          DO ir = 1, 3
            xc_grad_stress(ir, ig) = xc_grad_stress(ir, ig) - vtmp(i) * grad(i, ir + 1) * grad(i, ig + 1)
          END DO
        END DO
      END DO
    END IF

    etxc=(sgcc+sgcx)
  ELSEIF(nspin_den.EQ.2)THEN
!======================================================================
! nspin_den = 2: spin-polarized, split EXCHANGE and CORRELATION by ir
!======================================================================
    allocate(ex(1),ro(2),vsigma_tot(max_fft,3),vpot_tot(max_fft,2))
    vsigma_tot(:,:)=0.0d0
    vpot     = 0.0d0
    vpot_tot(:,:)=0.0d0
    vsigma_  = 0.0_dp

    DO ir=1,3
      IF(func_string(ir).ne.'NONE')then
        func_id = xc_f03_functional_get_number ( func_string(ir) )
        do i=1,nnr1
          nn     = 1
          ex(1)  = 0.0d0
          ro(1)  = rho(i,1)
          if(is_lsd_but_not)then
            ro(2)=0.0_dp
          else
            ro(2)=rho(i,2)
          endif

          call xc_f03_func_init(xc_func, func_id, XC_POLARIZED)
          xc_info = xc_f03_func_get_info(xc_func)
          select case (xc_f03_func_info_get_family(xc_info))
          case(XC_FAMILY_LDA)
            call xc_f03_lda_exc_vxc(xc_func,nn,fact*ro,ex(1),vpot(1))
          case(XC_FAMILY_GGA, XC_FAMILY_HYB_GGA)
            sigma_(1) = grad(i,1)
            IF( is_lsd_but_not ) THEN
              sigma_(3) = 0.0_dp
              sigma_(2) = 0.0_dp
              ro(2) = 0.0_dp
            ELSE
              sigma_(3) = grad(i,5)
              sigma_(2) =(grad(i,2)*grad(i,6)+grad(i,3)*grad(i,7)+grad(i,4)*grad(i,8))
            ENDIF

            call xc_f03_gga_exc_vxc(xc_func,nn,fact*ro,fact2*sigma_,ex(1),vpot,vsigma_)
            vsigma_tot(i,1) = vsigma_tot(i,1) + scale(ir) * vsigma_(1) * fact3
            vsigma_tot(i,2) = vsigma_tot(i,2) + scale(ir) * vsigma_(3) * fact3
            vsigma_tot(i,3) = vsigma_tot(i,3) + scale(ir) * vsigma_(2) * fact3*0.5_dp
          case default
            write(6,'(2A)') 'ERROR: cal_vpot_ex: functional family not supported: ', trim(func_string(ir))
            stop 1
          end select
          CALL xc_f03_func_end(xc_func)

          ex_tot(i,ir) = ex_tot(i,ir) + scale(ir)* (ex(1)*(ro(1)+ro(2)))
          vpot_tot(i,:)= vpot_tot(i,:) + scale(ir)*vpot(:)
        ENDDO
      ENDIF
    ENDDO

    ! Split ex_tot into exchange (ir=1, plus combined-XC slot ir=3)
    ! and correlation (ir=2). See nspin_den=1 branch above for the
    ! rationale on folding slot 3 into the exchange channel.
    do i=1,nnr1
      ex_ex(i)   = ex_tot(i,1) + ex_tot(i,3)
      ex_corr(i) = ex_tot(i,2)

      ! We have only total vpot_tot and vsigma_tot; treat them as exchange channel
      vpot_ex(i,1) = vpot_tot(i,1)
      vpot_ex(i,2) = vpot_tot(i,2)
      vpot_corr(i,1) = 0.0_dp
      vpot_corr(i,2) = 0.0_dp

      vsigma_ex(i,1) = vsigma_tot(i,1)
      vsigma_ex(i,2) = vsigma_tot(i,2)
      vsigma_ex(i,3) = vsigma_tot(i,3)
      vsigma_corr(i,1) = 0.0_dp
      vsigma_corr(i,2) = 0.0_dp
      vsigma_corr(i,3) = 0.0_dp
    enddo

    DO i = 1,nnr1
      rhoa   = MAX(rho(i,1),0.0_dp)
      IF( is_lsd_but_not ) THEN
        rhob = 0.0_dp
      ELSE
        rhob   = MAX(rho(i,2),0.0_dp)
      ENDIF
      rho_tmp = rhoa + rhob

      IF (rho_tmp.GT.0.1_dp*gc_cutoff) THEN
        IF (rho_tmp.GT.4.0_dp*gc_cutoff) THEN
          smoo  = 1.0_dp
          dsmoo = 0.0_dp
        ELSE
          texp=EXP(3.0_dp*(1.0_dp-rho_tmp/gc_cutoff))
          smoo=1.0_dp/(1.0_dp+texp)
          dsmoo=3.0_dp/gc_cutoff * texp*smoo*smoo
        ENDIF

        sx = ex_ex(i)
        sc = ex_corr(i)

        v1xa = vpot_ex(i,1)
        v1ca = vpot_corr(i,1)
        v1xb = vpot_ex(i,2)
        v1cb = vpot_corr(i,2)

        v2xa = vsigma_ex(i,1)
        v2ca = vsigma_corr(i,1)
        v2xb = vsigma_ex(i,2)
        v2cb = vsigma_corr(i,2)
        v2xab = vsigma_ex(i,3)
        v2cab = vsigma_corr(i,3)

        sgcx  = sgcx + smoo*sx
        sgcc  = sgcc + smoo*sc

        v1a_     = dsmoo*(sx+sc) + smoo*(v1xa+v1ca)
        v2a_     = smoo*(v2xa+v2ca)
        v1b_     = dsmoo*(sx+sc) + smoo*(v1xb+v1cb)
        v2b_     = smoo*(v2xb+v2cb)
        v2ab_    = smoo*(v2xab+v2cab)

      ELSE
        v1a_     = 0.0_dp
        v1b_     = 0.0_dp
        v2a_     = 0.0_dp
        v2b_     = 0.0_dp
        v2ab_    = 0.0_dp
      ENDIF

      vpotr(i) = v1a_
      IF(.NOT.is_lsd_but_not)vpotrb(i) = v1b_
      vtmp(i) = v2a_
      IF(.NOT.is_lsd_but_not)vtmpb(i) = v2b_
      IF(.NOT.is_lsd_but_not)vtmpab(i) = v2ab_
    ENDDO
    IF (want_stress) THEN
      DO i = 1, nnr1
        DO ig = 1, 3
          DO ir = 1, 3
            xc_grad_stress(ir, ig) = xc_grad_stress(ir, ig) &
                 - vtmp(i) * grad(i, ir + 1) * grad(i, ig + 1)
            IF (.NOT. is_lsd_but_not) THEN
              xc_grad_stress(ir, ig) = xc_grad_stress(ir, ig) &
                   - vtmpb(i) * grad(i, ir + 5) * grad(i, ig + 5) &
                   - vtmpab(i) * (grad(i, ir + 1) * grad(i, ig + 5) + grad(i, ir + 5) * grad(i, ig + 1))
            END IF
          END DO
        END DO
      END DO
    END IF

    etxc=(sgcc+sgcx)
  ELSE
    WRITE(*,*)"!== -- ERROR IN nspin_den VALUE -- ==!"
  ENDIF
!-------------------------------------------------------------------------------------------------------------------
  IF(nspin_den==1)THEN
    WORK=(0._dp,0._dp)
    DO IG=1,NNR1
      WORK(IG)  = dcmplx( v_pot(IG,1),0.D0)
    ENDDO
    CALL fft_forward(work)
    DO IR=1,NGRHO_l
      vpotg(ir)=work(map_grid1d_p(ir))
    ENDDO
!-------------------------------------------------------------------------------------------------------------------
    do i =1,nnr1
      vpotr(i) = vpotr(i) + CMPLX(0.0_dp,vtmp(i)*grad(i,2),kind=dp)
    enddo
    CALL  fft_forward(vpotr)
    DO ig=1,ngrho_l
      vfac=twopibya*gvec(1,ig)
      FA  = vpotr(map_grid1d_p(ig)) + vpotr(map_grid1d_m(ig))
      FB  = vpotr(map_grid1d_p(ig)) - vpotr(map_grid1d_m(ig))
      vg1 = 0.5_dp*CMPLX(REAL(fa),AIMAG(fb),kind=dp)
      vg2 = 0.5_dp*CMPLX(AIMAG(fa),-REAL(fb),kind=dp)
      vpotg(ig) = vpotg(ig) + vg1 - vfac*uimag*vg2
    ENDDO

    vpotr=(0._dp,0._dp)
    DO ir=1,nnr1
      vpotr(ir) = CMPLX(vtmp(ir)*grad(ir,3),vtmp(ir)*grad(ir,4),kind=dp)
    ENDDO

    CALL  fft_forward(vpotr)
    DO ig=1,ngrho_l
      vfac2=twopibya*gvec(2,ig)
      vfac3=twopibya*gvec(3,ig)
      FA  = vpotr(map_grid1d_p(ig)) + vpotr(map_grid1d_m(ig))
      FB  = vpotr(map_grid1d_p(ig)) - vpotr(map_grid1d_m(ig))
      vg1 = 0.5_dp*CMPLX(REAL(fa),AIMAG(fb),kind=dp)
      vg2 = 0.5_dp*CMPLX(AIMAG(fa),-REAL(fb),kind=dp)
      vpotg(ig) = vpotg(ig) - vfac2*uimag*vg1 - vfac3*uimag*vg2
    ENDDO

    vpotr=(0._dp,0._dp)
    DO ig=1,ngrho_l
      vpotr(map_grid1d_p(ig)) = vpotg(ig)
      vpotr(map_grid1d_m(ig)) = CONJG(vpotg(ig))
    ENDDO

    CALL fft_backward(vpotr)

    v_pot(:,1)=vpotr
  ELSE
!***************************************************************************
! ALPHA
!***************************************************************************
    WORK=(0._dp,0._dp)
    DO IG=1,NNR1
      WORK(IG)  = dcmplx( v_pot(IG,1),0.D0)
    ENDDO
    CALL fft_forward(work)
    DO IR=1,NGRHO_l
      vpotg(ir)=work(map_grid1d_p(ir))
    ENDDO
!-------------------------------------------------------------------------------------------------------------------
    do i =1,nnr1
      vpotr(i) = vpotr(i) + CMPLX(0.0_dp,vtmp(i)*grad(i,2),kind=dp)+CMPLX(0.0_dp,vtmpab(i)*grad(i,6),kind=dp)
    enddo
    CALL  fft_forward(vpotr)
    DO ig=1,ngrho_l

      vfac=twopibya*gvec(1,ig)
      FA  = vpotr(map_grid1d_p(ig)) + vpotr(map_grid1d_m(ig))
      FB  = vpotr(map_grid1d_p(ig)) - vpotr(map_grid1d_m(ig))
      vg1 = 0.5_dp*CMPLX(REAL(fa),AIMAG(fb),kind=dp)
      vg2 = 0.5_dp*CMPLX(AIMAG(fa),-REAL(fb),kind=dp)
      vpotg(ig) = vpotg(ig) + vg1 - vfac*uimag*vg2

    ENDDO

    vpotr=(0._dp,0._dp)
    DO ir=1,nnr1
      vpotr(ir) = CMPLX(vtmp(ir)*grad(ir,3),vtmp(ir)*grad(ir,4),kind=dp)&
           +CMPLX(vtmpab(ir)*grad(ir,7),vtmpab(ir)*grad(ir,8),kind=dp)

    ENDDO

    CALL  fft_forward(vpotr)
    DO ig=1,ngrho_l
      vfac2=twopibya*gvec(2,ig)
      vfac3=twopibya*gvec(3,ig)
      FA  = vpotr(map_grid1d_p(ig)) + vpotr(map_grid1d_m(ig))
      FB  = vpotr(map_grid1d_p(ig)) - vpotr(map_grid1d_m(ig))
      vg1 = 0.5_dp*CMPLX(REAL(fa),AIMAG(fb),kind=dp)
      vg2 = 0.5_dp*CMPLX(AIMAG(fa),-REAL(fb),kind=dp)
      vpotg(ig) = vpotg(ig) - vfac2*uimag*vg1 - vfac3*uimag*vg2
    ENDDO

    vpotr=(0._dp,0._dp)
    DO ig=1,ngrho_l
      vpotr(map_grid1d_p(ig)) = vpotg(ig)
      vpotr(map_grid1d_m(ig)) = CONJG(vpotg(ig))
    ENDDO

    CALL fft_backward(vpotr)

    v_pot(:,1)=vpotr

!***************************************************************************
    WORK=(0._dp,0._dp)
    DO IG=1,NNR1
      WORK(IG)  = dcmplx( v_pot(IG,2),0.D0)
    ENDDO
    CALL fft_forward(work)
    vpotg=(0.0_dp,0.0_dp)
    DO IR=1,NGRHO_l
      vpotg(ir)=work(map_grid1d_p(ir))
    ENDDO
!-----------------------------------------------------------
    DO ir=1,nnr1
      vpotrb(ir) = vpotrb(ir) + CMPLX(0.0_dp,vtmpb(ir)*grad(ir,6),kind=dp)+ CMPLX(0.0_dp,vtmpab(ir)*grad(ir,2),kind=dp)
    ENDDO
    CALL  fft_forward(vpotrb)
    DO ig=1,ngrho_l
      vfac=twopibya*gvec(1,ig)
      FA  = vpotrb(map_grid1d_p(ig)) + vpotrb(map_grid1d_m(ig))
      FB  = vpotrb(map_grid1d_p(ig)) - vpotrb(map_grid1d_m(ig))
      vg1 = 0.5_dp*CMPLX(REAL(fa),AIMAG(fb),kind=dp)
      vg2 = 0.5_dp*CMPLX(AIMAG(fa),-REAL(fb),kind=dp)
      vpotg(ig) = vpotg(ig) + vg1 - vfac*uimag*vg2
    ENDDO

    vpotrb=(0._dp,0._dp)
    DO ir=1,nnr1
      vpotrb(ir) = CMPLX(vtmpb(ir)*grad(ir,7),vtmpb(ir)*grad(ir,8),kind=dp)+&
           CMPLX(vtmpab(ir)*grad(ir,3),vtmpab(ir)*grad(ir,4),kind=dp)
    ENdDO
    CALL  fft_forward(vpotrb)
    DO ig=1,ngrho_l
      vfac2=twopibya*gvec(2,ig)
      vfac3=twopibya*gvec(3,ig)
      FA  = vpotrb(map_grid1d_p(ig)) + vpotrb(map_grid1d_m(ig))
      FB  = vpotrb(map_grid1d_p(ig)) - vpotrb(map_grid1d_m(ig))
      vg1 = 0.5_dp*CMPLX(REAL(fa),AIMAG(fb),kind=dp)
      vg2 = 0.5_dp*CMPLX(AIMAG(fa),-REAL(fb),kind=dp)
      vpotg(ig) = vpotg(ig) - vfac2*uimag*vg1 - vfac3*uimag*vg2
    ENDDO

    vpotrb=(0._dp,0._dp)
    DO ig=1,ngrho_l
      vpotrb(map_grid1d_p(ig)) = vpotg(ig)
      vpotrb(map_grid1d_m(ig)) = CONJG(vpotg(ig))
    ENDDO

    CALL fft_backward(vpotrb)
    v_pot(:,2)=vpotrb
  ENDIF

  IF (any_nlcc) THEN
    IF (ALLOCATED(vxc_r)) THEN
      IF (SIZE(vxc_r, 1) /= INT(nnr1) .OR. SIZE(vxc_r, 2) /= nspin_den) DEALLOCATE(vxc_r)
    END IF
    IF (.NOT. ALLOCATED(vxc_r)) ALLOCATE(vxc_r(nnr1, nspin_den))
    vxc_r(1:nnr1, 1:nspin_den) = v_pot(1:nnr1, 1:nspin_den) - vpot_nlcc_save(1:nnr1, 1:nspin_den)
    dV = cell_volume / (DBLE(nrgrids(1)) * DBLE(nrgrids(2)) * DBLE(nrgrids(3)))
    IF (nspin_den == 2) THEN
      q_spin1 = SUM(rho_nlcc_save(1:nnr1, 1))
      q_spin2 = SUM(rho_nlcc_save(1:nnr1, 2))
      CALL MPI_GlobSumR2s(q_spin1)
      CALL MPI_GlobSumR2s(q_spin2)
      q_spin1 = dV * q_spin1
      q_spin2 = dV * q_spin2
      IF (ionode) WRITE(*, '(A,ES24.16,A,ES24.16)') &
        'NLCC valence integrals: spin1=', q_spin1, ' spin2=', q_spin2
    END IF
    IF (.NOT. nlcc_reported) THEN
      q_val = SUM(rho_nlcc_save(1:nnr1, 1))
      IF (nspin_den == 2) q_val = q_val + SUM(rho_nlcc_save(1:nnr1, 2))
      q_core = SUM(rho_c_r(1:nnr1))
      CALL MPI_GlobSumR2s(q_val)
      CALL MPI_GlobSumR2s(q_core)
      IF (ionode) WRITE(*, '(A,ES24.16)') 'NLCC integral rho_v + rho_c = ', dV * (q_val + q_core)
      nlcc_reported = .TRUE.
    END IF
    rho(1:nnr1, 1:nspin_den) = rho_nlcc_save(1:nnr1, 1:nspin_den)
    DEALLOCATE(rho_nlcc_save, vpot_nlcc_save)
  END IF

  CALL MPI_GlobSumR2s(etxc)
  IF (want_stress) THEN
    nr1 = nrgrids(1)
    nr2 = nrgrids(2)
    nr3 = nrgrids(3)
    dV = cell_volume / DBLE(nr1 * nr2 * nr3)
    xc_vrho = 0.0_dp
    DO i = 1, nnr1
      xc_vrho = xc_vrho + (v_pot(i, 1) - v_before(i, 1)) * rho_v_save(i, 1)
      IF (nspin_den == 2) xc_vrho = xc_vrho + (v_pot(i, 2) - v_before(i, 2)) * rho_v_save(i, 2)
    END DO
    xc_vrho = dV * xc_vrho
    xc_grad_stress = dV * xc_grad_stress
    CALL MPI_GlobSumR2s(xc_vrho)
    CALL MPI_GlobSumR2(xc_grad_stress, 9)
    DEALLOCATE(rho_v_save, v_before)
  END IF

  deallocate(work)
  deallocate(scr_v,scr_vtmp,ex,ro,vsigma_tot,vpot_tot,vpotrb,vpotr,vpotg)
  CALL tm_stop(TM_VPOT_XC)   ! timing
  END SUBROUTINE cal_vpot_ex

  SUBROUTINE GRAD_CAL(ro_r,grad)
  USE cell_types, ONLY: nnr1, ngrho, NGRHO_l, twopibya, gvec
  USE fft_maps, ONLY: MAX_FFT, map_grid1d_p, map_grid1d_m
  USE constants
  USE gvectors
  USE kinds
  USE fft_interface
  IMPLICIT NONE
  INTEGER I,IG,IR
  COMPLEX(KIND=dp), DIMENSION(:), POINTER :: scr_v,scr_vtmp,work
  REAL(KIND=DP)ro_r(nnr1),grad(nnr1,4)

  ALLOCATE(scr_v(MAX_FFT),scr_vtmp(ngrho))
  ALLOCATE(WORK(MAX_FFT))

  WORK=(0._dp,0._dp)
  DO IG=1,NNR1
    WORK(IG)  = DCMPLX(ro_r(ig),0.D0)
  ENDDO
  CALL fft_forward(WORK)
  DO IR=1,NGRHO_l
    SCR_VTMP(IR)= WORK(map_grid1d_p(IR))
  ENDDO

  scr_v=(0._dp,0._dp)

  DO IG=1,NGrho_l
    scr_v(map_grid1d_p(IG))=scr_VTMP(IG)-twopibya*gvec(1,IG)*scr_VTMP(IG)
    scr_v(map_grid1d_m(IG))=DCONJG(scr_VTMP(IG)+twopibya*Gvec(1,IG)*scr_VTMP(IG))
  ENDDO
  CALL fft_backward(scr_V)

  DO IR=1,NNR1
    GRAD(IR,1)=DIMAG(SCR_V(IR))*DIMAG(SCR_V(IR))
    GRAD(IR,2)=DIMAG(SCR_V(IR))
  ENDDO

  scr_v=(0._dp,0._dp)
  DO IG=1,NGRHO_L
    scr_v(map_grid1d_p(IG))=twopibya*(UIMAG*Gvec(2,IG)-Gvec(3,IG))*scr_VTMP(IG)
    scr_v(map_grid1d_m(IG))=twopibya*(-UIMAG*Gvec(2,IG)+gvec(3,IG))*DCONJG(scr_VTMP(IG))
  ENDDO
  CALL fft_backward(scr_V)

  DO IR=1,NNR1
    GRAD(IR,1)=GRAD(IR,1)+DREAL(scr_V(IR)*DCONJG(scr_V(IR)))
    GRAD(IR,3)=DREAL(scr_V(IR))
    GRAD(IR,4)=DIMAG(SCR_V(IR))
  ENDDO
  deallocate(work,scr_vtmp,scr_v)
  END SUBROUTINE

END MODULE xc
