
  FUNCTION GetEquationType(im)
  
  USE ModGlobal
  
  IMPLICIT NONE
  
  INTEGER :: GetEquationType
  
  INTEGER, INTENT(IN) :: im
  
  SELECT CASE ( im )
    CASE ( ADVEC_EQ_LOW:ADVEC_EQ_UPP )
      GetEquationType = ADVEC_EQ
    CASE ( ADVEC_DIFF_EQ_LOW:ADVEC_DIFF_EQ_UPP )
      GetEquationType = ADVEC_DIFF_EQ
    CASE DEFAULT
      WRITE(*,*) 'ERROR - Invalid method!'
      STOP
  END SELECT ! im
  
  END FUNCTION GetEquationType