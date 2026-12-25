! -----------------------------------------------------------------------------
! Origin: adapted from CPMD (https://github.com/CPMD-code), MIT License.
! Structure factors (eigr) follow CPMD conventions.
! -----------------------------------------------------------------------------
MODULE exp_igr
  CONTAINS

  SUBROUTINE exp_igrxfactor
  USE max_parameter_pp
  ! Phase 4: pull symbols from domain modules (was system_data_types facade).
  USE kinds, ONLY: dp
  USE cell_types, ONLY: b_cell, inyh, ngpw_l, ngrho_l, nrgrids, twopibya
  USE ions_types, ONLY: any_nlcc, atco, atom_p_sp, atom_t, eigr, eigr_pw, eigrxrhos, eigrxvps, iatpt, rhos, sp_t, vps
  USE nlcc, ONLY: nlcc_density_update
  USE kinds
  USE constants

  IMPLICIT NONE
  INTEGER    nh1,nh2,nh3,isa,is,ia,i,j,k,ig,natx
  COMPLEX*16, dimension(:,:),allocatable ::ei1,ei2,ei3
  COMPLEX*16 dp1,dp2,dp3,dm1,dm2,dm3,ei10,ei20,ei30,tm_dp,tm_dm,ei123
  REAL(KIND=dp)    sum1,sum2,sum3,sum_1,sum_2,sum_3
  INTEGER nr1s,nr2s,nr3s,iat
  REAL(kind=dp) b1(3),b2(3),b3(3)

  IF (ASSOCIATED(eigr)) DEALLOCATE(eigr)
  IF (ASSOCIATED(eigr_pw)) DEALLOCATE(eigr_pw)
  IF (ASSOCIATED(eigrxrhos)) DEALLOCATE(eigrxrhos)
  IF (ASSOCIATED(eigrxvps)) DEALLOCATE(eigrxvps)
  IF (ASSOCIATED(iatpt)) DEALLOCATE(iatpt)
  ALLOCATE(eigr(ngrho_l,atom_t),eigrxrhos(ngrho_l),eigrxvps(ngrho_l),eigr_pw(ngpw_l,atom_t))

  nr1s=nrgrids(1)
  nr2s=nrgrids(2)
  nr3s=nrgrids(3)

  nh1=nr1s/2+1
  nh2=nr2s/2+1
  nh3=nr3s/2+1
      
  natx=2*(atom_t/2) + 1

  ALLOCATE(ei1(natx,(2*nr1s-1)))
  ALLOCATE(ei2(natx,(2*nr2s-1)))
  ALLOCATE(ei3(natx,(2*nr3s-1)))
  ALLOCATE(iatpt(2,atom_t))

  ei1(:,:)=(0._dp,0._dp)
  ei2(:,:)=(0._dp,0._dp)
  ei3(:,:)=(0._dp,0._dp)

  eigrxrhos(:)=(0._dp,0._dp)
  eigrxvps(:)=(0._dp,0._dp)
  iat=0
  DO is=1,sp_t
    DO ia=1,atom_p_sp(is)
      iat=iat+1
      iatpt(1,iat)=ia
      iatpt(2,iat)=is
    ENDDO
  ENDDO

  DO isa =1,atom_t
    ia=iatpt(1,isa)
    is=iatpt(2,isa)
        sum1=b_cell(1,1)*atco(1,ia,is)+b_cell(2,1)*atco(2,ia,is)+&
     &       b_cell(3,1)*atco(3,ia,is)
        sum2=b_cell(1,2)*atco(1,ia,is)+b_cell(2,2)*atco(2,ia,is)+&
     &       b_cell(3,2)*atco(3,ia,is)
        sum3=b_cell(1,3)*atco(1,ia,is)+b_cell(2,3)*atco(2,ia,is)+&
     &       b_cell(3,3)*atco(3,ia,is)


    sum_1=twopibya*sum1
    sum_2=twopibya*sum2
    sum_3=twopibya*sum3

    ei1(isa,1)=DCMPLX(1.0d0,0.0d0)
    ei2(isa,1)=DCMPLX(1.0d0,0.0d0)
    ei3(isa,1)=DCMPLX(1.0d0,0.0d0)
    dp1=DCMPLX(DCOS(sum_1),-DSIN(sum_1))
    dp2=DCMPLX(DCOS(sum_2),-DSIN(sum_2))
    dp3=DCMPLX(DCOS(sum_3),-DSIN(sum_3))
    dm1=DCONJG(dp1)
    dm2=DCONJG(dp2)
    dm3=DCONJG(dp3)

    tm_dp=dp1
    tm_dm=dm1
    DO i=2,nr1s
      ei1(isa,i)=tm_dp
      tm_dp=tm_dp*dp1
      ei1(isa,nr1s+i-1)=tm_dm
      tm_dm=tm_dm*dm1
    ENDDO

    tm_dp=dp2
    tm_dm=dm2
    DO j=2,nr2s
      ei2(isa,j)=tm_dp
      tm_dp=tm_dp*dp2
      ei2(isa,nr2s+j-1)=tm_dm
      tm_dm=tm_dm*dm2
    ENDDO

    tm_dp=dp3
    tm_dm=dm3
    DO k=2,nr3s
      ei3(isa,k)=tm_dp
      tm_dp=tm_dp*dp3
      ei3(isa,nr3s+k-1)=tm_dm
      tm_dm=tm_dm*dm3
    ENDDO

    ei10=1.d0/ei1(isa,nh1)
    ei20=1.d0/ei2(isa,nh2)
    ei30=1.d0/ei3(isa,nh3)

    DO i=1,2*nr1s-1
      ei1(isa,i)=ei1(isa,i)*ei10
    ENDDO
    DO j=1,2*nr2s-1
      ei2(isa,j)=ei2(isa,j)*ei20
    ENDDO
    DO k=1,2*nr3s-1
      ei3(isa,k)=ei3(isa,k)*ei30
    ENDDO

  ENDDO

  DO isa=1,atom_t
    DO ig=1,ngrho_l
      eigr(ig,isa)=ei1(isa,inyh(1,ig))*ei2(isa,inyh(2,ig))*ei3(isa,inyh(3,ig))
    ENDDO
  ENDDO
   DO isa=1,atom_t
    DO ig=1,ngpw_l
      eigr_pw(ig,isa)=ei1(isa,inyh(1,ig))*ei2(isa,inyh(2,ig))*ei3(isa,inyh(3,ig))
    ENDDO
  ENDDO


  DO ig=1,ngrho_l
    DO isa=1,atom_t
      is=iatpt(2,isa)
      eigrxvps(ig)=eigrxvps(ig)+DCMPLX(DREAL(eigr(ig,isa))*vps(is,ig),DIMAG(eigr(ig,isa))*vps(is,ig))
      eigrxrhos(ig)=eigrxrhos(ig)+rhos(is,ig)*eigr(ig,isa)
   ENDDO
  ENDDO

  IF (any_nlcc) CALL nlcc_density_update

  DEALLOCATE(ei1,ei2,ei3,iatpt)
END SUBROUTINE exp_igrxfactor

  SUBROUTINE form_factor_upf
  USE max_parameter_pp
  ! Phase 4: pull symbols from domain modules (was system_data_types facade).
  USE kinds, ONLY: dp
  USE max_parameter_pp, ONLY: nspln, splnmax
  USE cell_types, ONLY: cell_volume, g0_stat, Gcutoff, hg, ngrho_l, twopibya, twopibya2
  USE cell_opt_types, ONLY: radial_g_margin
  USE ions_types, ONLY: meshv, raggio, rhos, rr, rw, sp_t, vps, vr, zv
  USE interpolgrid
  USE constants
  USE math

  IMPLICIT NONE

  INTEGER   is,ir,il,ierr,ig,i,isa
  REAL(kind=dp)    fint(splnmax), dfint(splnmax)
  REAL(kind=dp)    xg,xrg,flx, gtab
  REAL(KIND=dp),   DIMENSION(:,:),       POINTER ::voo
  REAL(KIND=dp),   DIMENSION(:),       POINTER ::vo
  REAL(KIND=dp),   DIMENSION(:),       POINTER :: ggnh

  IF (ASSOCIATED(vps)) DEALLOCATE(vps)
  IF (ASSOCIATED(rhos)) DEALLOCATE(rhos)
  ALLOCATE(VPS(sp_t,NGRHO_L),rhos(sp_t,NGRHO_L))
  ALLOCATE(voo(1:nspln,1:sp_t))
  ALLOCATE(vo(ngrho_l),ggnh(nspln))

  gtab = Gcutoff%rho * radial_g_margin
  DO il=1,nspln
      ggnh(il)=(il-1)*(gtab/DBLE(nspln-1))  !point grid from 0 to the table end
  ENDDO

  DO is=1,sp_t
    fint=0.0D0
    DO ir=1,meshv(is)
       fint(ir)=rr(ir,is)*rr(ir,is)*vr(ir,is,1)+zv(is)*derf(rr(ir,is)/raggio)*rr(ir,is)
    ENDDO

    voo=0.0D0 
    DO il=1,nspln
      !xg=sqrt(ggnh(il))*twopibya
      
      IF((sqrt(ggnh(il))*twopibya).gt.1.d-6) THEN
        ! UPF linear meshes (ONCVPSP) start at r=0, where sin(x)/x -> 1
        DO ir=1,meshv(is)
          xrg = rr(ir,is)*sqrt(ggnh(il))*twopibya
          IF(xrg.gt.1.d-12) THEN
            dfint (ir) = fint(ir)* SIN(xrg)/xrg*rw(ir,is)
          ELSE
            dfint (ir) = fint(ir)*rw(ir,is)
          ENDIF
        ENDDO
      ELSE
         DO IR=1,MESHV(IS)
            DFINT (IR) = FINT(IR) * RW(IR,IS)
         ENDDO
      ENDIF
      CALL simpsn (meshv(is), dfint(1), flx)
      VOO(IL,IS) = fourpi* FLX
    ENDDO
    CALL spline_inter(nspln,ggnh,voo(1,is),hg(1),vo(1),ngrho_l)
    DO ig=1,ngrho_l
      vps(is,ig)=(1.d0/cell_volume)*vo(ig)
    ENDDO
  ENDDO


   DO is=1,sp_t
    DO ig=1,ngrho_l
      rhos(is,ig)=-zv(is)*exp(-(0.25D0*(raggio*raggio)*hg(ig)*twopibya2))*(1.d0/cell_volume)
    ENDDO
   if(g0_stat) rhos(is,1)=-zv(is)*(1.d0/cell_volume)
  ENDDO
  DEALLOCATE(voo, vo, ggnh)
  RETURN
  END SUBROUTINE form_factor_upf

  SUBROUTINE form_factor
  USE max_parameter_pp
  ! Phase 4: pull symbols from domain modules (was system_data_types facade).
  USE kinds, ONLY: dp
  USE max_parameter_pp, ONLY: nspln, splnmax
  USE cell_types, ONLY: cell_volume, g0_stat, Gcutoff, hg, ngrho_l, twopibya, twopibya2
  USE cell_opt_types, ONLY: radial_g_margin
  USE ions_types, ONLY: l_local, lmax, meshv, raggio, rhos, rr, rw, sp_t, vps, vr, zv
  USE interpolgrid                                                                               
  USE constants                                                                             
  USE math

  IMPLICIT NONE
  INTEGER   is,ir,il,ierr,ig,i,isa
  REAL(kind=dp)    fint(splnmax), dfint(splnmax)
  REAL(kind=dp)    check,xg,xrg,flx, gtab
  REAL(KIND=dp),   DIMENSION(:,:),       POINTER ::voo
  REAL(KIND=dp),   DIMENSION(:),       POINTER ::vo
  REAL(KIND=dp),   DIMENSION(:),       POINTER :: ggnh
  LOGICAL  :: zer
  LOGICAL, SAVE :: radial_ready = .FALSE.

  IF (ASSOCIATED(vps)) DEALLOCATE(vps)
  IF (ASSOCIATED(rhos)) DEALLOCATE(rhos)
  ALLOCATE(VPS(sp_t,NGRHO_L),rhos(sp_t,NGRHO_L))
  ALLOCATE(voo(1:nspln,1:sp_t))
  ALLOCATE(vo(ngrho_l),ggnh(nspln))
  gtab = Gcutoff%rho * radial_g_margin

  ! The logarithmic mesh and the interpolation of vr onto it are done once.
  ! vr is overwritten in place, so a second call must not treat it as rr data.
  IF (.NOT. radial_ready) THEN
    DO is=1,sp_t
      rw(1,is)=rr(1,is)
      DO ir=2,meshv(is)
        rw(ir,is)=rw((ir-1),is)*EXP(LOG(rr(meshv(is),is)/rr(1,is))/DBLE(meshv(is)-1))
      ENDDO
      DO il=1,lmax(is)
        CALL intrp_grid(rr(1,is),meshv(is),rw(1,is),meshv(is),vr(1,is,il),splnmax)
      ENDDO
    END DO
    radial_ready = .TRUE.
  END IF

  DO is=1,sp_t
  fint=0.0D0
    DO ir=1,meshv(is)
      fint(ir)=(rw(ir,is)*rw(ir,is)*rw(ir,is)*vr(ir,is,l_local(is))+&
      &zv(is)*derf(rw(ir,is)/raggio)*rw(ir,is)*rw(ir,is))
      !  the width of the ionic charge distribution ,raggio,default value 1.2
      zer = DABS(rw(ir,is)).lt.1.d-8
      IF(.not.zer) THEN
        check = vr(ir,is,l_local(is))+zv(is)*derf(rw(ir,is)/raggio)/rw(ir,is)
      ELSE
        check = vr(ir,is,l_local(is))+2.d0*zv(is)/(DSQRT(pi)*raggio)
      ENDIF
      IF(DABS(check).lt.1.d-8) fint(ir)=0.d0
    ENDDO
    
    voo=0.0D0
    DO il=1,nspln
      ggnh(il)=(il-1)*gtab/DBLE(nspln-1)
      xg=sqrt(ggnh(il))*twopibya


      IF(xg.gt.1.d-6) THEN
        DO ir=1,meshv(is)
          xrg = rw(ir,is)*xg 
          dfint (ir) = fint(ir)* SIN(xrg)/xrg
        ENDDO
      ELSE
        CALL dcopy(meshv(is),fint(1),1,dfint(1),1)
      ENDIF
      CALL simpsn (meshv(is), dfint(1), flx)
      voo(il,is) = (LOG(rr(meshv(is),is)/rr(1,is))/DBLE(meshv(is)-1))*fourpi* flx
    ENDDO
    CALL spline_inter(nspln,ggnh,voo(1,is),hg(1),vo(1),ngrho_l)
    DO ig=1,ngrho_l
      vps(is,ig)=(1.d0/cell_volume)*vo(ig)
    ENDDO
  ENDDO !loop over speciese

  
  DO is=1,sp_t
    DO ig=1,ngrho_l
      rhos(is,ig)=-zv(is)*exp(-(0.25D0*(raggio*raggio)*hg(ig)*twopibya2))*(1.d0/cell_volume)
    ENDDO
  IF(g0_stat) rhos(is,1)=-zv(is)*(1.d0/cell_volume)
  ENDDO
  DEALLOCATE(VOO,vo,ggnh)
  RETURN
  END SUBROUTINE form_factor

  ! d vps(is,ig) / d hg(ig). vps already contains 1/Omega.
  ! The radial table is the same one form_factor / form_factor_upf interpolates.
  SUBROUTINE local_vloc_deriv(dvps)
    USE max_parameter_pp, ONLY: nspln, splnmax
    USE kinds, ONLY: dp
    USE cell_types, ONLY: cell_volume, Gcutoff, hg, ngrho_l, twopibya
    USE cell_opt_types, ONLY: radial_g_margin
    USE ions_types, ONLY: l_local, l_upf, lmax, meshv, raggio, rr, rw, sp_t, vr, zv
    USE interpolgrid
    USE constants
    USE math
    REAL(KIND=dp), INTENT(OUT) :: dvps(sp_t, ngrho_l)
    INTEGER :: is, ir, il, ig
    REAL(KIND=dp) :: fint(splnmax), dfint(splnmax)
    REAL(KIND=dp) :: check, xg, xrg, flx, gtab
    REAL(KIND=dp), ALLOCATABLE :: voo(:), vo(:), dvo(:), ggnh(:)
    LOGICAL :: zer

    ALLOCATE(voo(nspln), vo(ngrho_l), dvo(ngrho_l), ggnh(nspln))
    gtab = Gcutoff%rho * radial_g_margin
    DO il = 1, nspln
      ggnh(il) = (il - 1) * gtab / DBLE(nspln - 1)
    END DO

    DO is = 1, sp_t
      fint = 0.0_dp
      IF (l_upf) THEN
        DO ir = 1, meshv(is)
          fint(ir) = rr(ir, is) * rr(ir, is) * vr(ir, is, 1) + zv(is) * derf(rr(ir, is) / raggio) * rr(ir, is)
        END DO
      ELSE
        DO ir = 1, meshv(is)
          fint(ir) = rw(ir, is)**3 * vr(ir, is, l_local(is)) + &
               zv(is) * derf(rw(ir, is) / raggio) * rw(ir, is)**2
          zer = DABS(rw(ir, is)) < 1.0d-8
          IF (.NOT. zer) THEN
            check = vr(ir, is, l_local(is)) + zv(is) * derf(rw(ir, is) / raggio) / rw(ir, is)
          ELSE
            check = vr(ir, is, l_local(is)) + 2.0d0 * zv(is) / (DSQRT(pi) * raggio)
          END IF
          IF (DABS(check) < 1.0d-8) fint(ir) = 0.0d0
        END DO
      END IF
      voo = 0.0_dp
      DO il = 1, nspln
        xg = SQRT(ggnh(il)) * twopibya
        IF (xg > 1.0d-6) THEN
          DO ir = 1, meshv(is)
            IF (l_upf) THEN
              xrg = rr(ir, is) * xg
              IF (xrg > 1.0d-12) THEN
                dfint(ir) = fint(ir) * SIN(xrg) / xrg * rw(ir, is)
              ELSE
                dfint(ir) = fint(ir) * rw(ir, is)
              END IF
            ELSE
              xrg = rw(ir, is) * xg
              dfint(ir) = fint(ir) * SIN(xrg) / xrg
            END IF
          END DO
        ELSE
          IF (l_upf) THEN
            DO ir = 1, meshv(is)
              dfint(ir) = fint(ir) * rw(ir, is)
            END DO
          ELSE
            CALL dcopy(meshv(is), fint(1), 1, dfint(1), 1)
          END IF
        END IF
        CALL simpsn(meshv(is), dfint(1), flx)
        IF (l_upf) THEN
          voo(il) = fourpi * flx
        ELSE
          voo(il) = (LOG(rr(meshv(is), is) / rr(1, is)) / DBLE(meshv(is) - 1)) * fourpi * flx
        END IF
      END DO
      CALL spline_inter_d(nspln, ggnh, voo, hg(1), vo, dvo, ngrho_l)
      DO ig = 1, ngrho_l
        dvps(is, ig) = dvo(ig) / cell_volume
      END DO
    END DO
    DEALLOCATE(voo, vo, dvo, ggnh)
  END SUBROUTINE local_vloc_deriv

END MODULE exp_igr
