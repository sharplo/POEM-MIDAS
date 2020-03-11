
  SUBROUTINE ComputeErrorNorms(il)
  
  USE ModData
  USE ModGlobal
  
  IMPLICIT NONE
  
  INTEGER, INTENT(IN) :: il
  
  INTEGER :: ix,nx
          
  nx = levels(il)%nx  
     
! ******************************************************************************     
! Compute errors
! ******************************************************************************     
                    
  DO ix = 1,nx
    levels(il)%e(ix) = ABS(levels(il)%u(ix)-levels(il)%ue(ix))
    WRITE(IF_PGF_ERROR,*) levels(il)%x(ix),levels(il)%e(ix)    
  END DO ! ix
        
! ******************************************************************************     
! Compute error norms
! ******************************************************************************     
        
  levels(il)%l1 = 0.0D0
  levels(il)%l2 = 0.0D0
  levels(il)%l8 = -HUGE(1.0D0)
  
  DO ix = 1,nx
    levels(il)%l1 = levels(il)%l1 + levels(il)%e(ix)
    levels(il)%l2 = levels(il)%l2 + levels(il)%e(ix)**2
    levels(il)%l8 = MAX(levels(il)%e(ix),levels(il)%l8)
  END DO ! ix
  
  levels(il)%l1 = levels(il)%l1/DBLE(nx)
  levels(il)%l2 = SQRT(levels(il)%l2/DBLE(nx))
  
  END SUBROUTINE ComputeErrorNorms  