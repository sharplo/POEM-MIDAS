
  SUBROUTINE WriteApproxSolution(il)
  
  USE ModData
  USE ModGlobal
  
  IMPLICIT NONE
  
  INTEGER, INTENT(IN) :: il
  
  INTEGER :: ix
  
  DO ix = 1,levels(il)%nx
    WRITE(IF_PGF_APPROX,*) levels(il)%x(ix),levels(il)%u(ix)
  END DO ! ix
  
  END SUBROUTINE WriteApproxSolution