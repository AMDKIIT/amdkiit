! Phase 4 split of system_data_types: electronic degrees of freedom and their
! energies — states and occupations, wavefunction coefficients and gradients,
! density/potential, energy terms, spin setup and the XC/hybrid (HFX, ACE)
! functional selection.
MODULE electronic_state
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE :: dp

  INTEGER       :: nstate  !Number of electronic states
  INTEGER       :: tn_velec
  REAL(KIND=dp) :: charge 
  REAL(kind=dp), DIMENSION(:),  POINTER ::occ !NSTATE !TODO

  REAL(KIND=dp) :: etxc
  COMPLEX*16    :: eloc,eself,eh,ee,eion,elpp
  REAL(KIND=dp) :: exc,estat,enl,etotal,esr,ehfx
  REAL(KIND=dp) :: eke      !Kinetic Energy
  REAL(KIND=dp) :: foc(20),E_OLD
  REAL(KIND=dp)                                   :: gmax,gnorm

  COMPLEX(KIND=dp), DIMENSION(:,:),       POINTER :: psi,orb   !Wavefunction coefficients (G space)
  COMPLEX(KIND=dp), DIMENSION(:,:),       POINTER :: dorb,dir_prev
  COMPLEX(KIND=dp), DIMENSION(:,:),         POINTER :: rho_g
  REAL(KIND=dp),    DIMENSION(:,:),       POINTER :: v_pot,rho

  LOGICAL open_shell,is_lsd_but_not
  INTEGER MULTIPLICITY, NSPIN, n_el_up, n_el_down, nspin_den

  ! XC functional selection; *_low is the cheaper functional used on the inner
  ! MTS steps.
  CHARACTER(LEN=20):: func_string(3)
  REAL(kind=dp) :: scale(3)
  REAL(kind=dp) :: hfx_scale!L_XC,L_C,L_X
  CHARACTER(LEN=80) :: func_string_low(3)
  REAL(KIND=DP) :: scale_low(3)
  REAL(KIND=DP) :: hfx_scale_low
  LOGICAL :: is_hybrid_func
  LOGICAL       :: is_hybrid_func_low
  LOGICAL       :: use_ace,status_ace,switch_ace
  ! 0 keeps the historical ACE schedule (rebuild only on SCF step 1).
  ! N > 0 rebuilds every N steps and once more after convergence.
  INTEGER       :: ace_refresh_every = 0
  COMPLEX(dp), ALLOCATABLE :: ace_dorb(:,:)
END MODULE electronic_state
