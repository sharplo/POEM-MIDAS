
  MODULE ModInterfaces
  
  INTERFACE
  
  LOGICAL FUNCTION FloatEqual(a,b,tolIn)
    DOUBLE PRECISION, INTENT(IN) :: a,b
    DOUBLE PRECISION, INTENT(IN), OPTIONAL :: tolIn
  END FUNCTION FloatEqual
  
  FUNCTION GetEquationType(im)
    INTEGER :: GetEquationType
    INTEGER, INTENT(IN) :: im
  END FUNCTION GetEquationType
  
  END INTERFACE 
  
  END MODULE ModInterfaces