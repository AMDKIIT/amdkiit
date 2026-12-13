! K1 / spec section 6. k-point tables. The Gamma arrays orb, dorb, dir_prev, beta_psi
! and beta_g stay in their own modules with their current type and shape.
!
! Purpose
!   Storage for the k set, the compact per-k basis (igk, fft_idx_k, hgk) and
!   the later orbital arrays. K1 allocates only the k set and the basis.
!
! Public data
!   kpoints_present, kpt_active, fold_to_bz, kpt_from_list
!   nkpt, ngkx_l, kpt_mesh, kpt_shift, qmesh, k_nempty, kmax, gcut_list
!   xkf_in, xkf, xk, wk, ngk_l, ngk, igk, fft_idx_k, hgk
!   beta_g_k, orb_k, dorb_k, dir_prev_k, beta_psi_k are declared for later phases and are
!   not allocated in K1.
!
! Spec sections: D2, D3, D7, section 6.
! -----------------------------------------------------------------------------
MODULE kpoint_types
  USE kinds, ONLY: dp
  IMPLICIT NONE

  LOGICAL :: kpoints_present = .FALSE.
  LOGICAL :: kpt_active = .FALSE.
  LOGICAL :: fold_to_bz = .TRUE.
  LOGICAL :: kpt_from_list = .FALSE.
  ! K8. MESH only. false leaves the full mesh. true drops the later of each
  ! pair k and -k_folded (D3). The SCF stores the reduced set.
  LOGICAL :: kpt_time_reversal = .FALSE.
  ! K8. Optional exchange mesh. Absent (qmesh_set false) keeps the k mesh.
  ! qmesh_coarse is true when the three counts differ from kpt_mesh.
  LOGICAL :: qmesh_set = .FALSE.
  LOGICAL :: qmesh_coarse = .FALSE.
  INTEGER :: qmesh(3) = 0
  INTEGER :: nq_mesh = 0
  ! kq_map(ifull, iq) is the full-mesh index of k-q. Allocated only when
  ! qmesh_coarse. ifull is 1..nk_full and iq is 1..nq_mesh.
  INTEGER, ALLOCATABLE :: kq_map(:, :)
  INTEGER :: nkpt = 0
  ! Full mesh before time-reversal reduction. nk_full = nkpt when the flag is off.
  INTEGER :: nk_full = 0
  INTEGER :: ngkx_l = 0
  INTEGER :: kpt_mesh(3) = 0
  INTEGER :: kpt_shift(3) = 0
  ! Empty bands per spin on the k minimizer (5.14). 0 on the Gamma path,
  ! on the Davidson path, and when NBND_EXTRA is 0. Appended after the
  ! occupied columns: one set (closed shell) or spin 1 then spin 2.
  INTEGER :: k_nempty = 0
  REAL(dp) :: kmax = 0.0_dp
  REAL(dp) :: gcut_list = 0.0_dp

  REAL(dp), ALLOCATABLE :: xkf_in(:,:)
  REAL(dp), ALLOCATABLE :: xkf(:,:)
  REAL(dp), ALLOCATABLE :: xk(:,:)
  REAL(dp), ALLOCATABLE :: wk(:)
  ! Full-mesh Cartesian k, before reduction. HFX uses these with weight 1/nk_full.
  REAL(dp), ALLOCATABLE :: xk_full(:,:)
  ! tr_store(ifull) is the stored index of full-mesh point ifull.
  ! tr_partner(ifull) is true when that point was dropped and u = conj(u_stored).
  INTEGER,  ALLOCATABLE :: tr_store(:)
  LOGICAL,  ALLOCATABLE :: tr_partner(:)
  INTEGER,  ALLOCATABLE :: ngk_l(:)
  INTEGER,  ALLOCATABLE :: ngk(:)
  INTEGER,  ALLOCATABLE :: igk(:,:)
  INTEGER,  ALLOCATABLE :: fft_idx_k(:,:)
  REAL(dp), ALLOCATABLE :: hgk(:,:)

  ! Later phases. Left unallocated in K1.
  REAL(dp),    ALLOCATABLE :: beta_g_k(:,:,:,:)
  COMPLEX(dp), ALLOCATABLE :: orb_k(:,:,:)
  COMPLEX(dp), ALLOCATABLE :: dorb_k(:,:,:)
  COMPLEX(dp), ALLOCATABLE :: dir_prev_k(:,:,:)
  COMPLEX(dp), ALLOCATABLE :: beta_psi_k(:,:,:)
END MODULE kpoint_types
