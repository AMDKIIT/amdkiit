MODULE md_tools

USE kinds
USE mympi
USE max_parameter_pp
USE constants
USE run_control, ONLY: temperature, n_it, n_sy, l_sinr, gamma_sinr, tau_sinr, time_step, md
USE ions_types, ONLY: ndof, atvel, atke, sp_t, atmass, z, atom_p_sp, temp_inst, w_sy, v1_sinr, &
     na_max, v2_sinr, atco, atom_t, symbol, atpe, atte, force
USE yamlread
USE random 

IMPLICIT NONE
REAL(KIND=DP) :: sigma_vel, sigma_sinr, t_ke, lambda_sinr, sinr_mass_1, &
                 sinr_mass_2, lbylp1, emgt, em2gt, sqe2gt, esinr

REAL(KIND=DP) :: com(3)

CONTAINS

SUBROUTINE init_vel(ndof,temperature,atvel,atke)

INTEGER :: is, ia, ndof
REAL(KIND=DP) :: ran(3), rnd1, rnd2, rnd3
REAL(KIND=DP) :: temperature,atvel(:,:,:),atke

atvel(:,:,:) = 0.0_dp

CALL uniform_rnd(3,ran)

DO is=1,sp_t
   sigma_vel=dsqrt((temperature*kboltz)/atmass(z(is)))
   DO ia=1,atom_p_sp(is)
      rnd1=2.0_dp*pi*ran(1)
      rnd2=2.0_dp*pi*ran(2)
      rnd3=2.0_dp*pi*ran(3)
      
      atvel(1,ia,is)=DSQRT(DLOG(ran(2))*(-2.0_dp))*DCOS(rnd1)*sigma_vel
      atvel(2,ia,is)=DSQRT(DLOG(ran(2))*(-2.0_dp))*DSIN(rnd1)*sigma_vel
      atvel(3,ia,is)=DSQRT(DLOG(ran(3))*(-2.0_dp))*DCOS(rnd2)*sigma_vel
   ENDDO
ENDDO

  CALL temp_ke(ndof,atvel,temp_inst,atke)

  CALL remove_lin_momentum(atvel)

  CALL rescale_atvel(ndof,temperature,atvel,atke) !scale the velocities
  CALL temp_ke(ndof,atvel,temp_inst,atke)

END SUBROUTINE init_vel

SUBROUTINE init_sinr
    INTEGER :: i,ia,is,j,k
    REAL(KIND=DP) ::  w1, w2, w3, w4

    n_it=1
    n_sy=7
    l_sinr=4


    ALLOCATE(w_sy(n_sy))
    ALLOCATE(v1_sinr(l_sinr,3,na_max,sp_t),v2_sinr(l_sinr,3,na_max,sp_t))

    gamma_sinr=2.5D-4 !in au
    tau_sinr=400.d0 !in au

    lbylp1=REAL(l_sinr,kind=dp)/REAL((l_sinr+1),kind=dp)
    t_ke=temperature*kboltz   ! set target kinetic energy in hartree
    sinr_mass_1=t_ke*tau_sinr**2
    sinr_mass_2=sinr_mass_1

    lambda_sinr=REAL(l_sinr,kind=DP)*t_ke
    sigma_sinr = DSQRT((2.d0 * gamma_sinr * t_ke)/sinr_mass_2)
    emgt=DEXP(-gamma_sinr*time_step) ! time_step in au
    em2gt=DEXP(-2.0_dp*gamma_sinr*time_step)
    sqe2gt=DSQRT((1.0_dp-em2gt)/(2.0_dp*gamma_sinr))


    IF(n_sy==3)THEN

      w1=1.351207
      w2=-1.7024
      w3=1.351207

      w_sy(1)=w1/DFLOAT(n_it)
      w_sy(2)=w2/DFLOAT(n_it)
      w_sy(3)=w3/DFLOAT(n_it)

    ELSE IF(n_sy==7)THEN
       w1=0.7845136d0
        w2=0.2355732d0
        w3=-1.1776799d0
        w4=1.d0-2.d0*(w1+w2+w3)

        w_sy(1)=w1/DFLOAT(n_it)
        w_sy(2)=w2/DFLOAT(n_it)
        w_sy(3)=w3/DFLOAT(n_it)
        w_sy(4)=w4/DFLOAT(n_it)
        w_sy(5)=w3/DFLOAT(n_it)
        w_sy(6)=w2/DFLOAT(n_it)
        w_sy(7)=w1/DFLOAT(n_it)

    ENDIF


END SUBROUTINE init_sinr

SUBROUTINE vel_sinr(atvel,v1_sinr,v2_sinr)
    REAL(KIND=DP) :: atvel(:,:,:),v1_sinr(:,:,:,:),v2_sinr(:,:,:,:)
    INTEGER :: i,ia,is,j,k
    REAL(DP) :: width, fact, rnd1,ran(2),vsq

    v1_sinr(:,:,:,:)=0.0_dp
    v2_sinr(:,:,:,:)=0.0_dp


! INITIALIZE THERMOSTAT VARIABLES RANDOMLY
! SCALE VELOCITIES SO THAT ISOKINETIC CONSTRAINT IS STRICTLY FOLLOWED
    width=DSQRT(t_ke/sinr_mass_2)
   DO is=1,sp_t
      DO ia=1,atom_p_sp(is)
        DO k=1,3
          DO j=1,l_sinr
            CALL uniform_rnd(2,ran)
            rnd1=2.0_DP*pi*ran(1)
            v1_sinr(j,k,ia,is)=DSQRT(DLOG(ran(2))*(-2.0_DP))*DCOS(rnd1)
            v2_sinr(j,k,ia,is)=DSQRT(DLOG(ran(2))*(-2.0_DP))*DSIN(rnd1)
            v2_sinr(j,k,ia,is)=v2_sinr(j,k,ia,is)*width
          ENDDO

           vsq=atvel(k,ia,is)**2.d0
           DO j=1,l_sinr
              vsq=vsq+v1_sinr(j,k,ia,is)**2.d0
           ENDDO

           vsq=DSQRT(vsq)

           atvel(k,ia,is)=atvel(k,ia,is)/vsq

           DO j=1,l_sinr
              v1_sinr(j,k,ia,is)=v1_sinr(j,k,ia,is)/vsq
           ENDDO

           atvel(k,ia,is)=atvel(k,ia,is)/(DSQRT(atmass(z(is))/(REAL(l_sinr,kind=dp)*t_ke)))

           DO j=1,l_sinr
              v1_sinr(j,k,ia,is)=v1_sinr(j,k,ia,is)/(DSQRT(sinr_mass_1/(REAL((l_sinr+1),kind=DP)*t_ke)))
           ENDDO

        ENDDO
      ENDDO
    ENDDO

END SUBROUTINE vel_sinr

SUBROUTINE temp_ke(ndof,atvel,temp_inst,atke)
    REAL(KIND=DP) :: atvel(:,:,:), temp_inst, atke

    REAL(KIND=DP) :: mv2
    INTEGER :: is, ia, ndof

    mv2=0.0_dp
    DO is=1,sp_t
       DO ia=1,atom_p_sp(is)
          mv2=mv2+atmass(z(is))*(atvel(1,ia,is)**2+atvel(2,ia,is)**2+atvel(3,ia,is)**2) 
       ENDDO
    ENDDO  
    IF(md%use_sinr)THEN
            temp_inst=(mv2*au_to_K)/((real(ndof,kind=dp))*lbylp1) ! IF SINR
    ELSE
            temp_inst=(mv2*au_to_K)/(real(ndof,kind=dp))
    ENDIF
    
    atke=0.5_dp*mv2

END SUBROUTINE temp_ke

SUBROUTINE rescale_atvel(ndof,temperature,atvel,atke)
  REAL(KIND=dp) :: temperature,atvel(:,:,:),atke

  REAL(kind=dp) :: scal
  INTEGER :: is, ia, ndof

  CALL temp_ke(ndof,atvel,temp_inst,atke) !calculate instanteneous temp
  scal=DSQRT(temperature/temp_inst)
    DO is=1,sp_t
       DO ia=1,atom_p_sp(is)
          atvel(1:3,ia,is)=atvel(1:3,ia,is)*scal
       ENDDO
    END DO

  atke=atke*scal*scal

END SUBROUTINE rescale_atvel

SUBROUTINE remove_lin_momentum(atvel)

  REAL(KIND=8) :: atvel(:,:,:)
  !
  REAL(KIND=8) :: rlm(3)
  INTEGER :: ia, is
  REAL(KIND=8) :: totmass

  rlm(1:3)=0.d0
  totmass=0.d0
  DO is=1,sp_t
     DO ia=1,atom_p_sp(is)
        rlm(1)=rlm(1) + atvel(1,ia,is)*atmass(z(is))
        rlm(2)=rlm(2) + atvel(2,ia,is)*atmass(z(is))
        rlm(3)=rlm(3) + atvel(3,ia,is)*atmass(z(is))
        totmass=totmass+atmass(z(is))
     ENDDO
  END DO
  rlm(1:3)=rlm(1:3)/totmass
  DO is=1,sp_t
     DO ia=1,atom_p_sp(is)
        atvel(1,ia,is)=atvel(1,ia,is) - rlm(1)
        atvel(2,ia,is)=atvel(2,ia,is) - rlm(2)
        atvel(3,ia,is)=atvel(3,ia,is) - rlm(3)
     ENDDO
  END DO

END SUBROUTINE remove_lin_momentum

SUBROUTINE get_com(com,atco)
  IMPLICIT NONE
  REAL(KIND=8) :: atco(:,:,:), com(3)
  !
  INTEGER :: ia,is, k
  DO k=1,3
     com(k) = 0.d0
     DO is=1,sp_t
        DO ia=1,atom_p_sp(is)
           com(k)=com(k) + atco(k,ia,is)
        ENDDO
     END DO

     com(k)=com(k)/dble(na_max) 
  END DO
END SUBROUTINE get_com

SUBROUTINE shift_com(com,atco)
  IMPLICIT NONE
  REAL (KIND=8) :: com(3), atco(:,:,:)

  INTEGER :: ia, is, k
  REAL (KIND=8) :: newcom(3)

  CALL get_com(newcom,atco)

     DO is=1,sp_t
        DO ia=1,atom_p_sp(is)
           DO k=1,3
              atco(k,ia,is)=atco(k,ia,is)-(newcom(k)-com(k))
           ENDDO
     END DO
  END DO
END SUBROUTINE shift_com


SUBROUTINE write_md_trajectory(imd,atom_t,atco,atvel)

REAL(KIND=DP) :: atco(:,:,:),atvel(:,:,:)
INTEGER :: atom_t, imd

INTEGER :: is, ia

OPEN(101,FILE="MD_TRAJECTORY.xyz",STATUS="unknown",position="APPEND")
WRITE(101,*)atom_t
WRITE(101,*)"MD STEP=",imd

DO is=1,sp_t
   DO ia=1,atom_p_sp(is)
      WRITE(101,'(A,6f16.6)')&
        symbol(z(is)),atco(1:3,ia,is)/angs2bohr,atvel(1:3,ia,is)/angs2bohr
   ENDDO
ENDDO

CLOSE(101)

END SUBROUTINE write_md_trajectory

SUBROUTINE write_md_energy(imd,temp_inst,atpe,atte,tcpu)

REAL(KIND=DP) :: temp_inst, atpe, atte, tcpu
INTEGER :: imd

OPEN(201,FILE="MD_ENERGY.dat",STATUS="unknown",position="APPEND")
WRITE(201,'(T2,I10,F8.2,2F14.6,F9.2)')imd,temp_inst,atpe,atte,tcpu

CLOSE(201)

END SUBROUTINE write_md_energy

SUBROUTINE write_md_force(atco,force)

REAL(KIND=dp) :: atco(:,:,:),force(:,:,:)
INTEGER :: iat, ia, is

WRITE(*,'(/,T4,A,T18,A,T48,A)') 'ATOM','COORDINATES (BOHR)',&
         'FORCES (-GRADIENTS)'

iat=0
DO is=1,sp_t
   DO ia=1,atom_p_sp(is)
      iat=iat+1
      WRITE(*,'(1X,I3,2X,A2,3(F10.5),5X,3(1PE11.3))')&
                iat,symbol(z(is)),atco(1:3,ia,is),force(1:3,ia,is)
   ENDDO
ENDDO

END SUBROUTINE write_md_force

SUBROUTINE write_md_info(imd,temp_inst,atpe,atte,tcpu)

REAL(kind=dp) :: temp_inst,atpe,tcpu,atte
INTEGER :: imd

WRITE(*,'(/,5X,A5,A15,A25,A25,A18)')"ISTEP","TEMP (K)", "KS ENERGY","TOT ENERGY","CPU TIME (s)"

WRITE(*,"(I10,5X,F12.4,2X,2(10X,E14.6),8X,F9.2)")imd,temp_inst,atpe,atte,tcpu

END SUBROUTINE write_md_info

SUBROUTINE read_sinr_info(v1_sinr,v2_sinr,esinr)
    INTEGER :: step, is, ia, j, k
    REAL(kind=dp) :: v1_sinr(:,:,:,:), v2_sinr(:,:,:,:),esinr

    DO is=1,sp_t
      DO ia=1,atom_p_sp(is)
        DO k=1,3
          DO j=1,l_sinr
            WRITE(601,*)&
                 step,j,esinr,v1_sinr(j,k,ia,is),v2_sinr(j,k,ia,is)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
END SUBROUTINE read_sinr_info

END MODULE md_tools
