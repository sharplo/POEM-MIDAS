
  LOGICAL FUNCTION FloatEqual(a,b,tolIn)
 
  DOUBLE PRECISION, INTENT(IN) :: a,b
  DOUBLE PRECISION, INTENT(IN), OPTIONAL :: tolIn

  DOUBLE PRECISION :: tol 

  FloatEqual = .FALSE.      

  IF ( PRESENT(tolIn) .EQV. .TRUE. ) THEN 
    tol = tolIn
  ELSE  
    tol = 10.0D0*EPSILON(1.0D0)
  END IF ! PRESENT

  IF ( ABS(a-b) <= (1.0D0 + 0.5D0*ABS(a+b))*tol ) THEN 
    FloatEqual = .TRUE.
  END IF ! ABS
      
  END FUNCTION FloatEqual