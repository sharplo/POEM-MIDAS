
  MODULE ModMS
  
  USE ModGlobal
  USE ModUserInput
  
  IMPLICIT NONE
    
  CONTAINS
  
! ******************************************************************************  
! Compute manufactured solution
! ******************************************************************************  
  
  FUNCTION GetMS(x,t)
  
  DOUBLE PRECISION :: GetMS
  
  DOUBLE PRECISION, INTENT(IN) :: x,t
  
  GetMS = COS(oMS*t)*COS(kMS*x)
  
  END FUNCTION GetMS

! ******************************************************************************  
! Compute source term 
! ******************************************************************************  

  FUNCTION GetSourceMS(x,t,dt,a,nu)
  
  DOUBLE PRECISION :: GetSourceMS
  
  DOUBLE PRECISION, INTENT(IN) :: a,dt,nu,t,x
  
  DOUBLE PRECISION :: dsdt,dsdx,s

  SELECT CASE ( ovsType )
    CASE ( OVS_TYPE_MES )
      s = 0.0D0
    CASE ( OVS_TYPE_MMS ) 
      s = -oMS      *SIN(oMS*t)*COS(kMS*x) & 
          -a*kMS    *COS(oMS*t)*SIN(kMS*x) & 
          +nu*kMS**2*COS(oMS*t)*COS(kMS*x)
  
      SELECT CASE (im)
        CASE ( ADVEC_EQ_LW, & 
               ADVEC_EQ_WB ) 
          dsdt = -oMS**2       *COS(oMS*t)*COS(kMS*x) & 
                 +a*oMS*kMS    *SIN(oMS*t)*SIN(kMS*x) & 
                 -nu*oMS*kMS**2*SIN(oMS*t)*COS(kMS*x)
     
          dsdx =  oMS*kMS  *SIN(oMS*t)*SIN(kMS*x) & 
                 -a*kMS**2 *COS(oMS*t)*COS(kMS*x) & 
                 -nu*kMS**3*COS(oMS*t)*SIN(kMS*x)
  
          s = s + 0.5D0*dt*(dsdt - a*dsdx)
      END SELECT ! im
    CASE DEFAULT 
      WRITE(*,*) 'ERROR - Reached default in GetSourceMS!'
      STOP
  END SELECT ! ovsType
  
  GetSourceMS = s
  
  END FUNCTION GetSourceMS
  
  END MODULE ModMS