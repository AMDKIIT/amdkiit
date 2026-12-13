MODULE update_sinr

USE kinds
USE mympi
USE max_parameter_pp
USE constants
USE run_control, ONLY: n_it, n_sy, time_step, l_sinr
USE ions_types, ONLY: atvel, v1_sinr, v2_sinr, w_sy, sp_t, atom_p_sp, atmass, z, force, atco, ndof
USE yamlread
USE random 
USE md_tools

CONTAINS

SUBROUTINE sinrup(atvel,v1_sinr,v2_sinr)
    REAL(kind=dp),INTENT(inout) :: atvel(:,:,:), v1_sinr(:,:,:,:), v2_sinr(:,:,:,:)

    INTEGER :: it,isy,i,ia,is,k,j,N
    REAL(kind=dp) :: step
    REAL(kind=dp) :: G, H, sum_H, aa

!-----------------------i L_N dt Operator-------------------------------!

    DO it=1,n_it
      DO isy=1,n_sy
        step=w_sy(isy)*time_step

        DO is=1,sp_t
          DO ia=1,atom_p_sp(is)
            DO k=1,3

!---------------Outer translation operator LN,2-----------------------------!

            DO j=1,l_sinr  ! thermostat chain
               G = (sinr_mass_1*v1_sinr(j,k,ia,is)**2.d0 - t_ke)/sinr_mass_2
               v2_sinr(j,k,ia,is)=v2_sinr(j,k,ia,is)+G * (step/4.d0)
            ENDDO

!---------------Inner translation operator LN,1-----------------------------!

            sum_H = atmass(z(is))*atvel(k,ia,is)**2
            DO j=1,l_sinr
              aa=DEXP(-v2_sinr(j,k,ia,is)*step*0.5_dp)
              sum_H=sum_H+lbylp1*sinr_mass_1*v1_sinr(j,k,ia,is)**2.d0*aa*aa
            ENDDO
            H = DSQRT(lambda_sinr/sum_H)
            atvel(k,ia,is)=atvel(k,ia,is)*H
            DO j=1,l_sinr
              aa=DEXP(-v2_sinr(j,k,ia,is)*step*0.5_dp)
              v1_sinr(j,k,ia,is)=v1_sinr(j,k,ia,is)*H*aa
              ENDDO

!---------------Outer translation operator LN,2-----------------------------!

            DO j=1,l_sinr
              G = (sinr_mass_1*v1_sinr(j,k,ia,is)**2.d0 - t_ke)/sinr_mass_2
              v2_sinr(j,k,ia,is)=v2_sinr(j,k,ia,is)+G * (step/4.d0)
            ENDDO

         ENDDO  ! end for k
       ENDDO    ! end for atom
      ENDDO
    ENDDO
    ENDDO
  END SUBROUTINE sinrup

  SUBROUTINE velup_sinr(atvel,v1_sinr,force)
    REAL(KIND=DP),INTENT(inout) :: atvel(:,:,:), v1_sinr(:,:,:,:)
    REAL(KIND=DP),INTENT(in) :: force(:,:,:)

    REAL(KIND=DP) :: a_s,b_s,s_s,sdot_s,arg_sinr,root_b
    INTEGER :: i,ia,is,k,j

!-----------------------i L_v dt Operator-------------------------------!
    DO is=1,sp_t
      DO ia=1,atom_p_sp(is)
       DO k=1,3

!--------UPDATE SYSTEM VELOCITIES-------------!

        a_s=(force(k,ia,is)*atvel(k,ia,is))/lambda_sinr
        b_s=force(k,ia,is)**2.d0/(atmass(z(is))*lambda_sinr)

        root_b=DSQRT(b_s)
        arg_sinr=time_step*root_b/2.d0

        IF (arg_sinr<(1.D-5))THEN
           s_s=(1.d0/root_b) * sinh_limit(arg_sinr)+(a_s/b_s) * (cosh_limit(arg_sinr)-1.d0)
           sdot_s=cosh_limit(arg_sinr)+(a_s/root_b) * sinh_limit(arg_sinr)
        ELSE
           s_s=(1.d0/root_b) * DSINH(arg_sinr) + (a_s/b_s) * (DCOSH(arg_sinr)-1.d0)
           sdot_s=DCOSH(arg_sinr) + (a_s/root_b) * DSINH(arg_sinr)
        ENDIF

        atvel(k,ia,is) = (atvel(k,ia,is)+(force(k,ia,is)/atmass(z(is)))*s_s)/sdot_s

!-----------UPDATE THERMOSTATS----------------!

        DO j=1,l_sinr
          v1_sinr(j,k,ia,is)=v1_sinr(j,k,ia,is)/sdot_s
        ENDDO

      ENDDO
     ENDDO
   ENDDO

  END SUBROUTINE velup_sinr

!!...................................................................!!
    FUNCTION sinh_limit(x)result(sinh_l)

    REAL(8) :: x
    REAL(8) :: sinh_l

    sinh_l=x+(x**3.D0)/6.D0

    END FUNCTION sinh_limit
!!...................................................................!!
    FUNCTION cosh_limit(x)result(cosh_l)

    REAL(8) :: x
    REAL(8) :: cosh_l

    cosh_l=1.d0+(x**2.D0)/2.D0+(x**4.d0)/24.d0

    END FUNCTION cosh_limit

!!..............................................................................!!
  SUBROUTINE posup_sinr(atco,atvel,v2_sinr)
    REAL(KIND=DP),INTENT(in) :: atvel(:,:,:)
    REAL(KIND=DP),INTENT(inout) :: atco(:,:,:),v2_sinr(:,:,:,:)
    REAL(KIND=DP) :: RND

    INTEGER :: i,j,k,ia,is

!-------------------------i L_u dt Operator-----------------------------!

    DO is=1,sp_t
      DO ia=1,atom_p_sp(is)
        DO k=1,3

            atco(k,ia,is) = atco(k,ia,is) + atvel(k,ia,is) * time_step
            DO j=1,l_sinr
                CALL random_force(RND)
                v2_sinr(j,k,ia,is)=v2_sinr(j,k,ia,is)*emgt+sigma_sinr*RND*sqe2gt
            ENDDO
         ENDDO
       ENDDO
    ENDDO
  END SUBROUTINE posup_sinr

!!.....................................................................................!!

  SUBROUTINE random_force(RND)
    REAL(KIND=DP) :: RND
    REAL(KIND=DP) :: ran(2),alfa1

! Create Gaussian Random Force

    CALL uniform_rnd(2,ran)
    alfa1=2.0_DP*pi*ran(2)

    RND = DSQRT(-(2.D0*DLOG(ran(1))))*DCOS(alfa1)

  END SUBROUTINE random_force

!!.....................................................................................!!

  SUBROUTINE sinr_cons(v1_sinr,atvel,esinr)

    REAL(KIND=DP),INTENT(in) :: atvel(:,:,:),v1_sinr(:,:,:,:)
    REAL(KIND=DP),INTENT(out) :: esinr
    INTEGER :: i,ia,is,k,j
    REAL(KIND=DP) :: kesinr, mv2

    esinr=0.d0
    kesinr=0.0_dp
    DO is=1,sp_t
      DO ia=1,atom_p_sp(is)
      DO k=1,3
        mv2=atmass(z(is))*atvel(k,ia,is)**2
        DO j=1,l_sinr
          kesinr=kesinr+sinr_mass_1*v1_sinr(j,k,ia,is)**2  ! calculate kinetic energy of SINR
        ENDDO
       esinr=mv2+kesinr*lbylp1 
      ENDDO
    ENDDO
    ENDDO

    esinr=esinr/(REAL(ndof,KIND=dp)) ! conserved quantity to check SINR

  END SUBROUTINE sinr_cons

  SUBROUTINE write_md_sinr(istep,v1_sinr,v2_sinr,esinr)

    INTEGER :: istep
    REAL(kind=dp) :: v1_sinr(:,:,:,:), v2_sinr(:,:,:,:),esinr
    INTEGER :: i,ia,is,k,j


    OPEN(unit=301,file='SINR_MD',status='unknown')

    DO is=1,sp_t
      DO ia=1,atom_p_sp(is)
        DO k=1,3
          DO j=1,l_sinr
            WRITE(301,'(I10,I5,2X,3E16.6)')&
                 istep,j,esinr,v1_sinr(j,k,ia,is),v2_sinr(j,k,ia,is)
          ENDDO
        ENDDO
      ENDDO
    ENDDO

   close(301)


   END SUBROUTINE write_md_sinr
END MODULE update_sinr
