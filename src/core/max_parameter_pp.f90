MODULE MAX_PARAMETER_PP
  INTEGER, PARAMETER :: splnmax=5020
  INTEGER, PARAMETER :: nspln=5000
  INTEGER, PARAMETER :: lmaxx=5
  INTEGER, PARAMETER :: spmax=10    ! species, checked by the coordinate reader
  INTEGER, PARAMETER :: atommax=100
  INTEGER, PARAMETER :: mpro=4
  ! UPF beta projectors per species; independent of the angular-momentum bound
  ! lmaxx (Phase 5: ONCVPSP Ti carries two projectors each for s, p and d).
  INTEGER, PARAMETER :: mbeta=8
  INTEGER, PARAMETER :: maxngh=120
END MODULE MAX_PARAMETER_PP

