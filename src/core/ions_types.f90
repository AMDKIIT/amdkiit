! Phase 4 split of system_data_types: atoms and species — coordinates,
! velocities and forces, MD/SINR state, structure factors, pseudopotential data
! (analytic, numeric and UPF), non-local projectors, atomic basis for the
! initial guess, and the ionic Hessian.
MODULE ions_types
  USE kinds, ONLY: dp
  USE max_parameter_pp, ONLY: splnmax, nspln, lmaxx, spmax, atommax, mpro, maxngh, mbeta
  IMPLICIT NONE
  PRIVATE :: dp, splnmax, nspln, lmaxx, spmax, atommax, mpro, maxngh, mbeta

  !CHARACTER,DIMENSION(atommax)                :: LABEL
  INTEGER:: sp_t
  CHARACTER(LEN=20):: species
  CHARACTER (LEN=80), DIMENSION(:), POINTER :: ppfile
  LOGICAL, DIMENSION(:), POINTER :: tkb   !>True if Kleinman-Bylander separable form
  INTEGER, DIMENSION(:), POINTER :: skip,l_local,atom_p_sp,lmax

  REAL(KIND=dp) :: rr(splnmax,atommax)
  INTEGER       :: atom_t,na_max
  REAL(KIND=dp) :: rw(splnmax,spmax)
  REAL(KIND=dp), PARAMETER :: raggio=1.2d0
  ! state_range(icpu,1:2): first/last KS state index on each rank (was CPMD NST12);
  ! nstate_local: count of states on this rank (was CPMD NORBPE; set in DISTRIBUTE_ORB)
  INTEGER,       DIMENSION(:,:),   POINTER ::iatpt => NULL(), state_range
  INTEGER,       DIMENSION(:),   POINTER ::iatpe
  INTEGER       :: nstate_local
  REAL(KIND=dp) :: wsg(spmax,maxngh)
  INTEGER       ::  nghtol(maxngh,spmax),nghcom(maxngh,spmax)! HOW TO CALCULATE NHX
  INTEGER       :: ngh(spmax),nl_angmom !TOTAL NUMBER OF NON-LOCAL ANGULAR MOMENTUM
  INTEGER       :: nghmax
  REAL(KIND=dp) :: wns(nspln,maxngh,spmax)

  REAL(KIND=dp),    DIMENSION(:,:,:),     POINTER :: beta_g => NULL()
  REAL(KIND=dp),    DIMENSION(:,:,:,:),   POINTER :: beta_psi
  REAL(KIND=dp),    DIMENSION(:,:,:,:,:), POINTER :: dfnl_g
  COMPLEX(KIND=dp), DIMENSION(:,:),       POINTER :: eigr => NULL(), eigr_pw => NULL()
  COMPLEX(KIND=dp), DIMENSION(:),         POINTER :: eigrxvps => NULL(), eigrxrhos => NULL()
  REAL(KIND=dp),    DIMENSION(:,:),       POINTER :: vps => NULL(), rhos => NULL()
  REAL(KIND=dp),    DIMENSION(:,:,:),     POINTER :: force

  REAL(KIND=dp),    DIMENSION(:,:,:),     POINTER :: atco  !atomic coordinates
  REAL(KIND=dp),    DIMENSION(:),         POINTER :: atcharge  !atomic charge
  REAL(KIND=dp),    DIMENSION(:,:,:),     POINTER :: atvel  !atomic velocities

  ! Molecular dynamics state (settings live in run_control)
  REAL(KIND=dp) :: atke, atpe, atte!, com(3)      !Atomic Kinetic Energy 
  REAL(KIND=dp) :: temp_inst
  INTEGER       :: ndof !Degrees of Freedom
  REAL(KIND=DP),    DIMENSION(:,:,:,:),   POINTER :: v1_sinr, v2_sinr !SINR variables
  REAL(KIND=DP),    DIMENSION(:),         POINTER :: w_sy !Suzuki-Yoshida Order
  REAL(KINd=DP) DTBYM(3*spmax*atommax)

  REAL(KIND=dp) :: atwt(99)
      DATA atwt /1.00797d0,  4.0026d0,    6.939d0,   9.0122d0,   10.811d0,&
     & 12.01115d0,14.0067d0,  15.9994d0,  18.9984d0,   20.183d0,&
     & 22.9898d0,  24.312d0,  26.9815d0,   28.086d0,  30.9738d0,&
     & 32.064d0,   35.453d0,   39.948d0,   39.102d0,   40.080d0,&
     & 44.956d0,   47.900d0,   50.942d0,   51.996d0,   54.938d0,&
     & 55.847d0,   58.933d0,   58.710d0,   63.540d0,   65.370d0,&
     & 69.720d0,   72.590d0,   74.922d0,   78.960d0,   79.909d0,&
     & 83.800d0,   85.470d0,   87.620d0,   88.905d0,   91.220d0,&
     & 92.906d0,   95.940d0,   98.000d0,  101.070d0,  102.905d0,&
     &106.400d0,  107.870d0,  112.400d0,  114.820d0,  118.690d0,&
     &121.750d0,  127.600d0,  126.904d0,  131.300d0,  132.905d0,&
     &137.340d0,  138.910d0,  140.120d0,  140.907d0,  144.240d0,&
     &147.000d0,  150.350d0,  151.960d0,  157.250d0,  158.924d0,&
     &162.500d0,  164.930d0,  167.260d0,  168.934d0,  173.040d0,&
     &174.970d0,  178.490d0,  180.948d0,  183.850d0,  186.200d0,&
     &190.200d0,  192.200d0,  195.090d0,  196.967d0,  200.590d0,&
     &204.370d0,  207.190d0,  208.980d0,  210.000d0,  210.000d0,&
     &222.000d0, 13*250.0d0/

  ! Pseudopotential data (analytic / numeric)
  INTEGER,          DIMENSION(:),         POINTER :: z,zv,xc_fun,meshv,meshw
  REAL(KIND=dp),    DIMENSION(:),         POINTER :: slatr_ex
  REAL(KIND=dp) :: vr(splnmax,spmax,lmaxx),rps(splnmax,spmax,lmaxx) !potential and wavefunction grid
  LOGICAL,  DIMENSION(:),         POINTER :: tnum!  Use of numerical values for PP
  REAL(KIND=dp), dimension(:),ALLOCATABLE :: mass
  CHARACTER(LEN=20),dimension(:),ALLOCATABLE::ppf,lmx,lcl
  REAL(KIND=DP)::    gnl(splnmax,spmax,lmaxx)
  REAL(KIND=DP)::    upf_gnl(splnmax,spmax,mbeta)
  ! UPF_IBETA(l+1,k,is): index into upf_gnl of the k-th beta projector with angular momentum l
  INTEGER ::          upf_ibeta(lmaxx,mpro,spmax)
  ! SG TODO 
  !REAL(KIND=DP)   RCSG(spmax)!,CLSG(MCFUN,spmax),
  !REAL(KIND=DP)      RCNL(LMAXX,spmax)
  REAL(KIND=DP)       HLSG(MPRO,MPRO,LMAXX,spmax)
  INTEGER       NPRO(LMAXX,spmax),LPVAL(LMAXX*LMAXX*MPRO,spmax)
  INTEGER             LFVAL(LMAXX*LMAXX*MPRO,spmax)
  INTEGER ::             PPLIST(LMAXX*4,2,spmax)

  ! UPF pseudopotential fields
  LOGICAL :: L_UPF
  ! NLCC (docs/nlcc/NLCC_PLAN.md C1). any_nlcc is false until a UPF header
  ! says core_correction is true. upf_rhoc is allocated only in that case.
  LOGICAL :: any_nlcc = .FALSE.
  LOGICAL, DIMENSION(:), POINTER :: upf_nlcc_on => NULL()
  REAL(kind=dp), DIMENSION(:,:), POINTER :: upf_rhoc => NULL()
  REAL(KIND=dp) :: upf_nlcc_q(spmax) = 0.0_dp
  INTEGER       :: upf_nghtol(maxngh,spmax),upf_nghcom(maxngh,spmax)! HOW TO CALCULATE NHX
  INTEGER       :: upf_ngh(spmax)!,nl_angmom !TO
  INTEGER       :: upf_nghmax
  LOGICAL, DIMENSION(:),    POINTER :: upf_l_coulomb
  CHARACTER (len=2), DIMENSION(:),    POINTER :: upf_element
  CHARACTER (len=2), DIMENSION(:),    POINTER :: upf_typ
  CHARACTER (len=20), DIMENSION(:),    POINTER :: upf_rel
  CHARACTER (len=100), DIMENSION(:),    POINTER :: upf_dft
  INTEGER,        DIMENSION(:),    POINTER :: upf_meshv,upf_lmax,upf_local,upf_nwfc,upf_nbeta !z,zv,xc_fun,meshv,meshw
  REAL(kind=dp),        DIMENSION(:,:),  POINTER :: upf_r,upf_rab,upf_vloc
  REAL(kind=dp),        DIMENSION(:),    POINTER :: upf_zp
  INTEGER,        DIMENSION(:,:),  POINTER :: upf_els_beta,upf_lll,upf_kbeta
  REAL(kind=dp),        DIMENSION(:,:),  POINTER :: upf_rcut,upf_rcutus,upf_oc,upf_epseu,upf_rcut_chi,rho_atom
  REAL(kind=dp),        DIMENSION(:,:,:),POINTER :: upf_beta,upf_chi
  ! l and label of each PP_CHI, l = -1 when the file does not give it
  INTEGER :: upf_chi_l(lmaxx,spmax) = -1
  CHARACTER(LEN=12) :: upf_chi_label(lmaxx,spmax) = ' '

  ! Atomic basis / shell data for the initial wavefunction guess
  INTEGER NSHELL(spmax)     !Number of shell n per species          
  INTEGER LSHELL(20,spmax)  !Number of orbital per species 
  INTEGER M1SHL,e_config(4,7,99)
  CHARACTER(LEN=2) SYMBOL(99)
  REAL(dp), DIMENSION(99) :: atom_mass
  REAL(dp), DIMENSION(99) :: atmass
  INTEGER nattot   !Total number of  orbitals
  INTEGER, DIMENSION(:),   POINTER:: NUMAOR !Number of  orbitals per species
  INTEGER:: NUMAORMAX
  real(kind=dp), dimension(:,:,:,:), ALLOCATABLE::cat
  real(kind=dp), dimension(:,:), ALLOCATABLE::oc

  ! Ionic Hessian for BFGS geometry optimization
  real(kind=dp), dimension(:,:), pointer :: HESSIAN
  Integer NODIM
END MODULE ions_types
