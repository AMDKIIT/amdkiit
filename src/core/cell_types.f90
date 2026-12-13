! Phase 4 split of system_data_types: simulation cell, cutoffs, real-space
! mesh dimensions and the plane-wave (G-vector) set with its distribution over
! ranks of the CP group.
MODULE cell_types
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE :: dp

  TYPE:: cut_off
   REAL(KIND=DP) :: pw  !> Wavefunction cutoff
   REAL(KIND=DP) :: rho !> Density cutoff
  END TYPE cut_off

  TYPE(cut_off)::cutoff  !> Real space
  TYPE(cut_off)::Gcutoff !> Reciprocal space

  CHARACTER (LEN=80)::cell_unit
  REAL(KIND=DP), DIMENSION(3)::primitive_vec,a_theta
  INTEGER :: user_mesh(3) = 0
  LOGICAL :: use_user_mesh = .FALSE.

  REAL(KIND=dp) :: a_cell_scale       !Parameter to scale the cell 
  REAL(KIND=dp) :: cell_volume, &        !Cell Volume
                   a_lattice, &
                   twopibya, &
                   twopibya2
  INTEGER       :: symmetry
  CHARACTER (LEN=30)::symmetry_str 
  INTEGER       :: nlp !Number of lattice point

  INTEGER(8)    :: NNR1
  INTEGER       :: ngpw, &   !Number of planewaves (< Gcutoff%pw)
                   ngrho,&   !Number of planewaves (< Gcutoff%rho)
                   ngpw_l,&  !Number of planewaves(< gcut_wf) on a processor iproc
                   ngrho_l,& !Number of planewaves(< Gcutoff%rho) on a processor iproc
                   g0_ip     !Processor ID holding g0
  LOGICAL       :: gamma_point, &
                   g0_stat   !TRUE if the processor is holding the g0 component 

  REAL(KIND=dp),    DIMENSION(:,:),       POINTER :: a_cell    !Lattice Vector
  REAL(KIND=dp),    DIMENSION(:,:),       POINTER :: b_cell    !Reciprocal Lattice Vector
  INTEGER,          DIMENSION(:),         POINTER :: nrgrids   !Number of real space grids
  INTEGER,          DIMENSION(:),         POINTER :: nrgrids_l !Number of real space grids (in each processor iproc)
  INTEGER,          DIMENSION(:),         POINTER :: nrlead    !Number of real space grids, leading dimension
  INTEGER,          DIMENSION(:),         POINTER :: nrlead_l  !Number of real space grids (in each processor iproc)
  INTEGER,          DIMENSION(:,:),       POINTER :: nrxplane  !realspace x-grid is distributed over processors (min,max indices)
  INTEGER,          DIMENSION(:,:),       POINTER :: inyh      !Stores grid index of a G-vector with G^2<Gcut_rho
  INTEGER,          DIMENSION(:,:),       POINTER :: Ggridinfo !Information on #grids,#rays on each processor
  INTEGER,          DIMENSION(:),         POINTER :: mapgp     !pointer to G vectors
  REAL(KIND=dp),    DIMENSION(:),         POINTER :: hg        !G.G values are stored
  REAL(KIND=dp),    DIMENSION(:,:),       POINTER :: gvec      !G-vecors
  INTEGER,          DIMENSION(:,:),       POINTER :: xrays_pw ! count of G-vec x-rays
  INTEGER,          DIMENSION(:),         POINTER :: ngvy       ! count of G-vec along y
  INTEGER,          DIMENSION(:),         POINTER :: ngvz       ! count of G-vec along z
  INTEGER                                         :: gstart_ygrid, gstart_zgrid,&
                                                     gend_ygrid,gend_zgrid
  INTEGER                                         :: max_nrgrid,max_ngrays,max_nhrays,max_nrlead
  ! mapgp of every rank in the group, gathered for restart I/O
  INTEGER, ALLOCATABLE :: mapgp_all(:,:)   ! (max rank size, ncpu) -- built once, IONODE only
END MODULE cell_types
