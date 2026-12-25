! -----------------------------------------------------------------------------
! Periodic wrapping of a Cartesian vector into the simulation cell.
! Crystal coordinates s = A^{-1} r are reduced to [-M/2, M/2], then
! r = A s. This is the minimum-image convention for every lattice, including
! a cell that has been strained or sheared. a_lattice is only the frozen
! reciprocal-space unit and is not used as a cell length.
! -----------------------------------------------------------------------------
    SUBROUTINE apply_pbc(X1,Y1,Z1,X2,Y2,Z2,M,A,IBRAV)
      USE cell_types, ONLY: b_cell, a_lattice, a_cell
      USE kinds
      IMPLICIT NONE

      REAL(kind=dp)  X1,Y1,Z1,X2,Y2,Z2,A
      INTEGER M,IBRAV
      REAL(kind=dp) :: r(3), s(3), test_1(3,3), xic

      r(1)=X1
      r(2)=Y1
      r(3)=Z1
      test_1 = b_cell / a_lattice
      CALL dgemv('T',3,3,1.0d0,test_1,3,r,1,0.0d0,s,1)
      xic = REAL(M, kind=dp)
      s(1)=s(1)-NINT(s(1)/xic)*xic
      s(2)=s(2)-NINT(s(2)/xic)*xic
      s(3)=s(3)-NINT(s(3)/xic)*xic
      CALL dgemv('T',3,3,1.0d0,TRANSPOSE(a_cell),3,s,1,0.0d0,r,1)
      X2=r(1)
      Y2=r(2)
      Z2=r(3)
    END SUBROUTINE apply_pbc

  SUBROUTINE rot(x1,y1,x0,y0,vv,isign)
    USE kinds
    REAL(kind=dp)                             :: x1, y1, x0, y0, vv(4)
    INTEGER                                  :: isign

    x0=x1*vv(3)+y1*vv(4)*REAL(isign,kind=dp)
    y0=-x1*vv(4)*REAL(isign,kind=dp)+y1*vv(3)
    RETURN
  END SUBROUTINE rot
