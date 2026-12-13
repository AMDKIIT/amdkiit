MODULE kinds
  ! dp stays KIND(1.d0): that is the kind of a double-precision literal.
  ! PRIVATE is required.  Under gfortran -std=f95 a referenced intrinsic is
  ! written into the module file, so a bare USE KINDS would import KIND and
  ! reject any local variable of that name.
  IMPLICIT NONE
  PRIVATE
  INTEGER, PARAMETER, PUBLIC :: dp=KIND(1.d0)
  INTEGER, PARAMETER, PUBLIC :: sp=KIND(1.0)
  INTEGER, PARAMETER, PUBLIC :: len_sp_name=32   !Length of the CHAR for subroutine name
END MODULE kinds
