SUBROUTINE spline_inter(n,xpp,ypp,intp_x,intp_y,intp_n)
USE spline
USE kinds

IMPLICIT NONE
  integer :: n
  REAL(kind=dp):: xpp(n),ypp(n),intp_x(intp_n)
  REAL(kind=dp),intent(out):: intp_y(intp_n)
  REAL(kind=dp), POINTER :: xp(:),yp(:)
  REAL(kind=dp), POINTER :: h(:),v(:),u(:),sdd(:)
  REAL(kind=dp) :: y, x

  INTEGER ::  i, ig, intp_n
  ALLOCATE(xp(n),yp(n))
  ALLOCATE(h(n),v(n),u(n),sdd(n))
!
  DO i=1,n
  xp(i)=xpp(i)
  yp(i)=ypp(i)
  END DO
!Setup the spline parameters for the given data
  CALL spline_params(n,xp,yp,h,v,u)

!Perform Gausselimination of tridiagonal method (Thomas Method)
  CALL spline_thomas(n,h,v,u,sdd)
  ! Each abscissa is interpolated on its own. A sheared cell leaves hg
  ! unsorted, so a value past the last node must not skip the rest.
  grid: DO i=1,intp_n
    x = intp_x(i)
    IF (x < xp(1)) x = xp(1)
    IF (x > xp(n)) THEN
      IF (x > xp(n) + 1.0e-8_dp) THEN
        WRITE(*,*) 'spline_inter: abscissa lies past the radial table', x, xp(n)
        STOP
      END IF
      x = xp(n)
    END IF
    CALL spline_hunt(n,x,xp,ig)
    CALL spline_interpolate(n,xp,yp,h,v,u,sdd,ig,x,y)
    intp_y(i)=y
  END DO grid
  DEALLOCATE(xp,yp,h,v,u,sdd)
END SUBROUTINE spline_inter

! Same interpolation as spline_inter, and the derivative dy/dx of that spline.
SUBROUTINE spline_inter_d(n,xpp,ypp,intp_x,intp_y,intp_dy,intp_n)
USE spline
USE kinds

IMPLICIT NONE
  integer :: n
  REAL(kind=dp):: xpp(n),ypp(n),intp_x(intp_n)
  REAL(kind=dp),intent(out):: intp_y(intp_n), intp_dy(intp_n)
  REAL(kind=dp), POINTER :: xp(:),yp(:)
  REAL(kind=dp), POINTER :: h(:),v(:),u(:),sdd(:)
  REAL(kind=dp) :: y, dy, x

  INTEGER ::  i, ig, intp_n
  ALLOCATE(xp(n),yp(n))
  ALLOCATE(h(n),v(n),u(n),sdd(n))
  DO i=1,n
    xp(i)=xpp(i)
    yp(i)=ypp(i)
  END DO
  CALL spline_params(n,xp,yp,h,v,u)
  CALL spline_thomas(n,h,v,u,sdd)
  DO i=1,intp_n
    x = intp_x(i)
    IF (x < xp(1)) x = xp(1)
    IF (x > xp(n)) THEN
      IF (x > xp(n) + 1.0e-8_dp) THEN
        WRITE(*,*) 'spline_inter_d: abscissa lies past the radial table', x, xp(n)
        STOP
      END IF
      x = xp(n)
    END IF
    CALL spline_hunt(n,x,xp,ig)
    CALL spline_interpolate_d(n,xp,yp,h,v,u,sdd,ig,x,y,dy)
    intp_y(i)=y
    intp_dy(i)=dy
  END DO
  DEALLOCATE(xp,yp,h,v,u,sdd)
END SUBROUTINE spline_inter_d
