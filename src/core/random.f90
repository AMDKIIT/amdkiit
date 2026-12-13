MODULE random
USE kinds

IMPLICIT NONE

PUBLIC :: uniform_rnd, set_random_seed

INTEGER, PARAMETER :: default_random_seed = 1
LOGICAL, SAVE :: generator_is_seeded = .FALSE.

CONTAINS

! Purpose
!   Initialise the Fortran uniform generator once from one integer.
!   A later call replaces that state. uniform_rnd does not reseed.
! Equation
!   None. RANDOM_SEED(PUT=seed_array), with every entry equal to seed_in.
! Arguments
!   seed_in   the integer from input RANDOM_SEED, or default_random_seed
! Parallelisation
!   No MPI. Each rank keeps its own generator. reading_input calls this
!   on every rank with the same integer, so every rank draws the same stream.
! Spec section
!   K0. Reproducible BOMD and MTS velocities. Not a k-point equation.

SUBROUTINE set_random_seed(seed_in)
   INTEGER, INTENT(IN) :: seed_in
   INTEGER :: nseed
   INTEGER, ALLOCATABLE :: put(:)

   CALL random_seed(SIZE=nseed)
   ALLOCATE(put(nseed))
   put = seed_in
   CALL random_seed(PUT=put)
   generator_is_seeded = .TRUE.
END SUBROUTINE set_random_seed

! Purpose
!   Draw n uniform numbers on (0,1) from the stream set by set_random_seed.
! Equation
!   None. Fortran RANDOM_NUMBER.
! Arguments
!   n   number of values requested
!   a   output values, length n
! Parallelisation
!   Local to the calling rank. No reduction.
! Spec section
!   K0. See set_random_seed.

SUBROUTINE uniform_rnd(n,a)
   INTEGER :: n
   REAL(KIND=DP), DIMENSION(n) :: a
   REAL(KIND=DP) :: rnd
   INTEGER :: i

   IF (.NOT. generator_is_seeded) CALL set_random_seed(default_random_seed)

   DO i=1,n
      CALL RANDOM_NUMBER(rnd)
      a(i)=rnd
   ENDDO
END SUBROUTINE uniform_rnd

END MODULE random
