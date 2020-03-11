
  SUBROUTINE ComputeExactSolution(il)
  
  USE ModData
  USE ModES
  USE ModGlobal
  USE ModMS
  USE ModUserInput
  
  IMPLICIT NONE
  
  INTEGER, INTENT(IN) :: il
  
  INTEGER :: ix

  SELECT CASE ( ovsType )
    CASE ( OVS_TYPE_MES )
      DO ix = 1,levels(il)%nx
        levels(il)%ue(ix) = GetES(levels(il)%cfl,levels(il)%dx,levels(il)%dt, & 
                                 levels(il)%x(ix),levels(il)%t)
      END DO ! ix                  
    CASE ( OVS_TYPE_MMS )    
      DO ix = 1,levels(il)%nx 
        levels(il)%ue(ix) = GetMS(levels(il)%x(ix),levels(il)%t)  
      END DO ! ix
    CASE DEFAULT
      WRITE(*,*) 'ERROR - Reached default!'
      STOP
  END SELECT ! ovsType
          
  END SUBROUTINE ComputeExactSolution