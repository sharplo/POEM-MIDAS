
  SUBROUTINE ComputeRHS(im,nx,dx,a,u,rhs)
  
  USE ModGlobal
  
  IMPLICIT NONE
  
  INTEGER, INTENT(IN) :: im,nx
  DOUBLE PRECISION, INTENT(IN) :: a,dx
  DOUBLE PRECISION, INTENT(IN) :: u(nx)
  DOUBLE PRECISION, INTENT(OUT) :: rhs(nx)
  
  INTEGER :: ix
  
  rhs(:) = 0.0D0
  
  SELECT CASE ( im )
    CASE ( ADVEC_EQ_RK2_U2 )
      rhs(1) = -a*(3.0D0*u(1) - 4.0D0*u(nx) + u(nx-1))/(2.0D0*dx)
      rhs(2) = -a*(3.0D0*u(2) - 4.0D0*u( 1) + u(nx  ))/(2.0D0*dx)

      DO ix = 3,nx
        rhs(ix) = -a*(3.0D0*u(ix) - 4.0D0*u(ix-1) + u(ix-2))/(2.0D0*dx) 
      END DO ! ix
    CASE ( ADVEC_EQ_RK4_C2 )
      rhs(1) = -a*(u(2) - u(nx))/(2.0D0*dx)

      DO ix = 2,nx-1
        rhs(ix) = -a*(u(ix+1) - u(ix-1))/(2.0D0*dx)
      END DO ! ix

      rhs(nx) = -a*(u(1) - u(nx-1))/(2.0D0*dx)
    CASE DEFAULT
      WRITE(*,*) 'ERROR - Reached default!'
      STOP
  END SELECT ! im
  
  END SUBROUTINE ComputeRHS