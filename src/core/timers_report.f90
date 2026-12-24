!==============================================================================
! MODULE timers_report
!------------------------------------------------------------------------------
! Purpose:
!   Reduce the timers of module timers over all MPI ranks and print the
!   timing report (and optionally a CSV file) at the end of the run.
!
! Public routines:
!   tm_report(csv_file)   close all timers, reduce, print on world rank 1
!
! Report content (wall-clock seconds):
!   * the ten sections with the largest self time, summed over all callers
!   * the call tree: each section below the section that called it
!   * level >= 2: totals of the FFT and the MPI wrappers over all callers
!   * notes: what the columns mean, repaired start/stop mismatches
!
! Column definitions:
!   calls      largest number of completed calls on any rank
!   incl       inclusive time, averaged over ranks (includes sub-sections)
!   self       self time, averaged over ranks (excludes sub-sections)
!   avg/call   (sum of incl over ranks) / (sum of calls over ranks)
!   %total     share of the total run time
!   max self   largest self time of any rank
!   imbal      100 * (max self / average self - 1), load imbalance over ranks.
!              Self time is used because ranks wait for each other in the MPI
!              calls inside a section, which makes inclusive times look equal.
!
! Call tree over ranks: ranks may have entered different sections (k-point
!   pools, I/O rank). merge_tree gives every rank the same list of call paths,
!   in the same order; paths a rank never entered count as zero there.
!
! Parallelisation: collective on MPI_COMM_WORLD (through mympi). Every rank
!   must call tm_report.
!==============================================================================
MODULE timers_report
  USE kinds, ONLY: dp
  USE timers
  USE mympi, ONLY: MPI_WorldStatsR
  USE parallel_env, ONLY: ionode, global_ncpu
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: tm_report

  INTEGER, PARAMETER :: name_len = 54          ! width of the section column
  INTEGER, PARAMETER :: rule_len = 129
  INTEGER, PARAMETER :: maxpath = tm_maxnode   ! call paths in the merged tree
  INTEGER, PARAMETER :: path_len = 512
  REAL(KIND=dp), PARAMETER :: hide_pct = 0.1_dp   ! smaller sections are not printed

  ! Values reduced over the ranks.
  TYPE :: stats
    INTEGER       :: id = 0                    ! timer
    INTEGER       :: depth = 0                 ! 0 = total
    INTEGER       :: parent = 0                ! position of the caller in path(:)
    INTEGER       :: node = 0                  ! node on this rank, 0 = never entered
    REAL(KIND=dp) :: calls_max = 0.0_dp, calls_sum = 0.0_dp
    REAL(KIND=dp) :: imin = 0.0_dp, iavg = 0.0_dp, imax = 0.0_dp   ! inclusive
    REAL(KIND=dp) :: smin = 0.0_dp, savg = 0.0_dp, smax = 0.0_dp   ! self
  END TYPE stats

  TYPE(stats), ALLOCATABLE, SAVE :: path(:)    ! call tree, depth first
  TYPE(stats), SAVE :: flat(tm_n)              ! per timer, all callers together
  INTEGER, SAVE :: npath = 0
  REAL(KIND=dp), SAVE :: r_total = 0.0_dp      ! average total run time

CONTAINS

  !----------------------------------------------------------------------------
  ! Purpose : print the timing report; see the module header.
  ! Arguments: csv_file (in) name of a CSV file written by world rank 1;
  !            blank = no file.
  ! Notes   : level 0 prints nothing (the level is the same on every rank).
  !----------------------------------------------------------------------------
  SUBROUTINE tm_report(csv_file)
    CHARACTER(LEN=*), INTENT(IN) :: csv_file
    INTEGER(tm_i8) :: calls
    REAL(KIND=dp) :: mx, x(2), xmin(2), xmax(2), xsum(2)
    REAL(KIND=dp), ALLOCATABLE :: c(:), t(:), s(:)
    INTEGER :: i

    IF (tm_get_level() == 0) RETURN
    CALL tm_close_all()

    ALLOCATE(path(maxpath))
    npath = 0
    CALL merge_tree(0, 0, 0)

    ALLOCATE(c(MAX(npath, tm_n)), t(MAX(npath, tm_n)), s(MAX(npath, tm_n)))
    DO i = 1, npath
      CALL tm_node_get(path(i)%node, calls, t(i), s(i))
      c(i) = REAL(calls, dp)
    END DO
    CALL reduce(path(1:npath), c, t, s)

    DO i = 1, tm_n
      flat(i)%id = i
      CALL tm_get(i, calls, t(i), s(i), mx)
      c(i) = REAL(calls, dp)
    END DO
    CALL reduce(flat, c, t, s)
    r_total = flat(TM_TOTAL)%iavg

    x = [REAL(tm_n_unbalanced(), dp), REAL(tm_n_lost(), dp)]
    CALL MPI_WorldStatsR(x, 2, xmin, xmax, xsum)

    IF (ionode) THEN
      CALL print_report(NINT(xmax(1)), xmax(2) > 0.0_dp .OR. npath >= maxpath)
      IF (LEN_TRIM(csv_file) > 0) CALL write_csv(TRIM(csv_file))
    END IF
    DEALLOCATE(path, c, t, s)
  END SUBROUTINE tm_report

  !----------------------------------------------------------------------------
  ! Purpose : append the children of a call-tree node to path(:), depth first
  !           and in the order of the timer ids, so that path(:) lists the same
  !           call paths on every rank.
  ! Arguments: node (in) node on this rank, 0 = the root or, below the first
  !            level, a path this rank never entered; up (in) its position in
  !            path(:), 0 = root; depth (in) depth of the children.
  ! Parallelisation: collective, one reduction per node. All decisions use
  !   reduced values only, so every rank makes the same sequence of calls.
  !----------------------------------------------------------------------------
  RECURSIVE SUBROUTINE merge_tree(node, up, depth)
    INTEGER, INTENT(IN) :: node, up, depth
    INTEGER :: child(tm_n), id, me
    REAL(KIND=dp) :: x(tm_n), xmin(tm_n), xmax(tm_n), xsum(tm_n)
    child = 0
    IF (node > 0 .OR. up == 0) THEN
      DO id = 1, tm_n
        child(id) = tm_node_child(node, id, .FALSE.)
      END DO
    END IF
    x = MERGE(1.0_dp, 0.0_dp, child > 0)
    CALL MPI_WorldStatsR(x, tm_n, xmin, xmax, xsum)
    DO id = 1, tm_n
      IF (xmax(id) < 0.5_dp) CYCLE
      IF (npath >= maxpath) RETURN
      npath = npath + 1
      me = npath
      path(me)%id = id
      path(me)%depth = depth
      path(me)%parent = up
      path(me)%node = child(id)
      CALL merge_tree(child(id), me, depth + 1)
    END DO
  END SUBROUTINE merge_tree

  !----------------------------------------------------------------------------
  ! Purpose : reduce calls c, inclusive t and self times s of this rank.
  !----------------------------------------------------------------------------
  SUBROUTINE reduce(r, c, t, s)
    TYPE(stats), INTENT(INOUT) :: r(:)
    REAL(KIND=dp), INTENT(IN) :: c(:), t(:), s(:)
    REAL(KIND=dp), ALLOCATABLE :: x(:), xmin(:), xmax(:), xsum(:)
    REAL(KIND=dp) :: nranks
    INTEGER :: n
    n = SIZE(r)
    nranks = REAL(MAX(1, global_ncpu), dp)
    ALLOCATE(x(3*n), xmin(3*n), xmax(3*n), xsum(3*n))
    x(1:n) = c(1:n);  x(n+1:2*n) = t(1:n);  x(2*n+1:3*n) = s(1:n)
    CALL MPI_WorldStatsR(x, 3*n, xmin, xmax, xsum)
    r%calls_max = xmax(1:n);   r%calls_sum = xsum(1:n)
    r%imin = xmin(n+1:2*n);    r%imax = xmax(n+1:2*n);    r%iavg = xsum(n+1:2*n) / nranks
    r%smin = xmin(2*n+1:3*n);  r%smax = xmax(2*n+1:3*n);  r%savg = xsum(2*n+1:3*n) / nranks
    DEALLOCATE(x, xmin, xmax, xsum)
  END SUBROUTINE reduce

  !----------------------------------------------------------------------------
  ! Purpose : print the tables (world rank 1 only).
  !----------------------------------------------------------------------------
  SUBROUTINE print_report(nunbal, incomplete)
    INTEGER, INTENT(IN) :: nunbal
    LOGICAL, INTENT(IN) :: incomplete
    CHARACTER(LEN=rule_len) :: rule, thin
    INTEGER :: i, nhidden
    REAL(KIND=dp) :: hidden

    rule = REPEAT('=', rule_len)
    thin = REPEAT('-', rule_len)

    WRITE(6,'(A)') ' '
    WRITE(6,'(1X,A)') rule
    WRITE(6,'(1X,A)') 'TIMING SUMMARY  (wall-clock time in seconds)'
    WRITE(6,'(1X,A,I0,A,I0,A,F12.3,A)') 'MPI ranks: ', global_ncpu, '   timing level: ', tm_get_level(), &
         '   total:', r_total, ' s'
    WRITE(6,'(1X,A)') rule

    CALL print_top(10)

    WRITE(6,'(1X,A)') thin
    WRITE(6,'(1X,A)') 'Call tree'
    CALL print_header()
    nhidden = 0
    hidden = 0.0_dp
    DO i = 1, npath
      ! A section is never longer than its caller, so whole branches are hidden.
      IF (path(i)%depth > 0 .AND. pct(path(i)%imax) < hide_pct) THEN
        nhidden = nhidden + 1
        hidden = hidden + path(i)%savg
      ELSE
        CALL print_row(path(i), path(i)%depth)
      END IF
    END DO
    IF (nhidden > 0) WRITE(6,'(1X,A,I0,A,F3.1,A,F8.3,A)') 'Not shown: ', nhidden, ' sections below ', &
         hide_pct, ' % of the total, together ', hidden, ' s'

    IF (tm_get_level() >= 2) THEN
      WRITE(6,'(1X,A)') thin
      WRITE(6,'(1X,A)') 'FFT and communication, all callers together (already contained in the call tree)'
      CALL print_header()
      ! TM_FFT and all timers after it in the enumerator list of module timers
      DO i = TM_FFT, tm_n
        IF (flat(i)%calls_max > 0.0_dp) CALL print_row(flat(i), 0)
      END DO
    END IF

    WRITE(6,'(1X,A)') rule
    WRITE(6,'(1X,A)') 'Notes:'
    WRITE(6,'(1X,A)') ' incl = time including sub-sections, self = time without them, both averaged over ranks.'
    WRITE(6,'(1X,A)') ' calls = largest count on any rank. max self, imbal% compare the self time of the ranks.'
    IF (tm_get_level() < 2) THEN
      WRITE(6,'(1X,A)') ' Level 1: kernels, FFT and MPI are not timed separately; their time is in the self time of the caller,'
      WRITE(6,'(1X,A)') ' and MPI waiting time can hide a load imbalance. For details add  TIMING: {LEVEL: 2}  to the input.'
    END IF
    IF (nunbal > 0) THEN
      WRITE(6,'(1X,A,I0,A,A)') ' WARNING: ', nunbal, ' timer start/stop mismatches were repaired; first: ', &
           TRIM(tm_first_unbalanced())
    END IF
    IF (incomplete) WRITE(6,'(1X,A)') ' WARNING: too many call paths; the call tree is incomplete (tm_maxnode).'
    WRITE(6,'(1X,A)') rule
  END SUBROUTINE print_report

  SUBROUTINE print_header()
    CHARACTER(LEN=name_len) :: first
    first = 'Section'
    WRITE(6,'(1X,A,A11,2A12,A8,A13,A12,A7)') first, 'calls', 'incl [s]', 'self [s]', '%total', &
         'avg/call [s]', 'max self', 'imbal%'
  END SUBROUTINE print_header

  SUBROUTINE print_row(r, depth)
    TYPE(stats), INTENT(IN) :: r
    INTEGER, INTENT(IN) :: depth
    CHARACTER(LEN=name_len) :: label
    label = REPEAT(' ', 2*MIN(depth, 15)) // tm_name(r%id)
    WRITE(6,'(1X,A,I11,2F12.3,F8.1,ES13.2,F12.3,F7.1)') label, NINT(r%calls_max, tm_i8), r%iavg, r%savg, &
         pct(r%iavg), ratio(r%iavg * REAL(MAX(1, global_ncpu), dp), r%calls_sum), r%smax, imbalance(r)
  END SUBROUTINE print_row

  !----------------------------------------------------------------------------
  ! Purpose : the nmax sections with the largest self time (where the time is
  !           really spent). Simple selection; tm_n is small.
  !----------------------------------------------------------------------------
  SUBROUTINE print_top(nmax)
    INTEGER, INTENT(IN) :: nmax
    LOGICAL :: left(tm_n)
    INTEGER :: k, i
    CHARACTER(LEN=name_len) :: label
    left = flat%savg > 0.0_dp
    label = 'Section'
    WRITE(6,'(1X,A,I0,A)') 'Top ', nmax, ' sections by self time, all callers together'
    WRITE(6,'(1X,A,A11,A12,A8,A14,A12,A7)') label, 'calls', 'self [s]', '%total', 'self/call [s]', 'max self', 'imbal%'
    DO k = 1, nmax
      IF (.NOT. ANY(left)) EXIT
      i = MAXLOC(flat%savg, DIM=1, MASK=left)
      left(i) = .FALSE.
      label = tm_name(i)
      WRITE(6,'(1X,A,I11,F12.3,F8.1,ES14.2,F12.3,F7.1)') label, NINT(flat(i)%calls_max, tm_i8), flat(i)%savg, &
           pct(flat(i)%savg), ratio(flat(i)%savg * REAL(MAX(1, global_ncpu), dp), flat(i)%calls_sum), &
           flat(i)%smax, imbalance(flat(i))
    END DO
  END SUBROUTINE print_top

  PURE FUNCTION ratio(a, b) RESULT(q)
    REAL(KIND=dp), INTENT(IN) :: a, b
    REAL(KIND=dp) :: q
    q = 0.0_dp
    IF (b > 0.0_dp) q = a / b
  END FUNCTION ratio

  FUNCTION pct(x) RESULT(p)
    REAL(KIND=dp), INTENT(IN) :: x
    REAL(KIND=dp) :: p
    p = 100.0_dp * ratio(x, r_total)
  END FUNCTION pct

  PURE FUNCTION imbalance(r) RESULT(p)
    TYPE(stats), INTENT(IN) :: r
    REAL(KIND=dp) :: p
    p = 0.0_dp
    IF (r%savg > 0.0_dp) p = 100.0_dp * MAX(0.0_dp, r%smax / r%savg - 1.0_dp)
  END FUNCTION imbalance

  !----------------------------------------------------------------------------
  ! Purpose : machine-readable dump of the complete call tree, one line per
  !           call path. Columns: path (names joined with /), name, depth,
  !           level, calls (max over ranks), inclusive min/avg/max [s], self
  !           min/avg/max [s]. Summing self_avg_s over all lines gives the run
  !           time; summing over equal names gives the totals of one timer.
  !----------------------------------------------------------------------------
  SUBROUTINE write_csv(fname)
    CHARACTER(LEN=*), INTENT(IN) :: fname
    CHARACTER(LEN=path_len) :: full
    INTEGER :: u, ios, i, j
    OPEN(NEWUNIT=u, FILE=fname, STATUS='REPLACE', ACTION='WRITE', IOSTAT=ios)
    IF (ios /= 0) THEN
      WRITE(6,'(1X,2A)') 'TIMING: cannot write ', fname
      RETURN
    END IF
    WRITE(u,'(A)') 'path,name,depth,level,calls,incl_min_s,incl_avg_s,incl_max_s,self_min_s,self_avg_s,self_max_s'
    DO i = 1, npath
      full = tm_name(path(i)%id)
      j = path(i)%parent
      DO WHILE (j > 0)
        full = TRIM(tm_name(path(j)%id)) // '/' // full
        j = path(j)%parent
      END DO
      WRITE(u,'(A,",",A,3(",",I0),6(",",ES12.6))') TRIM(full), TRIM(tm_name(path(i)%id)), path(i)%depth, &
           tm_level_of(path(i)%id), NINT(path(i)%calls_max, tm_i8), path(i)%imin, path(i)%iavg, path(i)%imax, &
           path(i)%smin, path(i)%savg, path(i)%smax
    END DO
    CLOSE(u)
  END SUBROUTINE write_csv

END MODULE timers_report
