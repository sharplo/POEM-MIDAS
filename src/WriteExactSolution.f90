
  SUBROUTINE WriteExactSolution(il)
  
  USE ModData
  USE ModGlobal
  
  IMPLICIT NONE
  
  INTEGER, INTENT(IN) :: il
  
  INTEGER :: ix
  
  DO ix = 1,levels(il)%nx
    WRITE(IF_PGF_EXACT,*) levels(il)%x(ix),levels(il)%ue(ix)
  END DO ! ix
  
  END SUBROUTINE WriteExactSolution