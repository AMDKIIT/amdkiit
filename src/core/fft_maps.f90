! Phase 4 split of system_data_types: index maps between the packed G-vector
! list and the 3D FFT grid, the scatter map used by the distributed FFT and
! its work buffers.
MODULE fft_maps
  USE kinds, ONLY: dp
  IMPLICIT NONE
  PRIVATE :: dp

  INTEGER,          DIMENSION(:),         POINTER :: map_grid1d_p !map3d to 1d grid
  INTEGER,          DIMENSION(:),         POINTER :: map_grid1d_m !map3d to 1d grid
  INTEGER                                         :: max_fft
  INTEGER,          DIMENSION(:),         POINTER :: xscatter_fft_cat !gather-scatter array !MSP
  INTEGER,          DIMENSION(:),         POINTER :: map_grid1d_p_pw,&
                                                     map_grid1d_m_pw
  COMPLEX(KIND=dp),       DIMENSION(:),         POINTER :: work1_fft, work2_fft
END MODULE fft_maps
