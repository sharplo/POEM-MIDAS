
  MODULE ModES
  
  USE ModGlobal
  USE ModUserInput
  
  IMPLICIT NONE
  
  PUBLIC
  PRIVATE :: ES1
  
  CONTAINS 
  
  
  FUNCTION GetES(cfl,dx,dt,x,t)
  
  DOUBLE PRECISION :: GetES
  
  DOUBLE PRECISION, INTENT(IN) :: cfl,dt,dx,t,x
  
  DOUBLE PRECISION :: d,xd
  
  IF ( t > 0.0D0 ) THEN 
    xd = cfl*dx*t/DBLE(dt) - (x-xl)
    d = MOD(xd,xr-xl)        
    GetES = ES1(xr-d)
  ELSE 
    GetES = ES1(x)
  END IF ! t
  
  END FUNCTION GetES  
  
  
  FUNCTION ES1(x)
  
  DOUBLE PRECISION :: ES1
  
  DOUBLE PRECISION, INTENT(IN) :: x
  
  ES1 = 0.25D0*(1.0D0 + EXP(-30.0D0*(x-0.5D0)**2))
!  ES1 = SIN(2.0D0*pi*x)
  
  END FUNCTION ES1
  
  
  END MODULE ModES