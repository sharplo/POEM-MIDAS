
  SUBROUTINE AllocateMemory(il)
  
  USE ModData
  USE ModUserInput
  
  IMPLICIT NONE
  
  INTEGER, INTENT(IN) :: il
  
  INTEGER :: ef,nx
  
  nx = levels(il)%nx
  
  ALLOCATE(levels(il)%x(nx),STAT=ef)
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot allocate memory!'
    STOP
  END IF ! ef
  
  ALLOCATE(levels(il)%u(nx),STAT=ef)
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot allocate memory!'
    STOP
  END IF ! ef

  ALLOCATE(levels(il)%ue(nx),STAT=ef) 
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot allocate memory!'
    STOP
  END IF ! ef

  ALLOCATE(levels(il)%un(nx),STAT=ef) 
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot allocate memory!'
    STOP
  END IF ! ef

  SELECT CASE ( im )
    CASE ( ADVEC_EQ_RK2_U2 )
      ALLOCATE(levels(il)%rhs(nx),STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot allocate memory!'
        STOP
      END IF ! ef
    CASE ( ADVEC_EQ_RK4_C2 )
      ALLOCATE(levels(il)%rhs(nx),STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot allocate memory!'
        STOP
      END IF ! ef

      ALLOCATE(levels(il)%rhsSum(nx),STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot allocate memory!'
        STOP
      END IF ! ef
    CASE ( ADVEC_EQ_BTCS )
      ALLOCATE(levels(il)%a(nx),STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot allocate memory!'
        STOP
      END IF ! ef       

      ALLOCATE(levels(il)%b(nx),STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot allocate memory!'
        STOP
      END IF ! ef       

      ALLOCATE(levels(il)%c(nx),STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot allocate memory!'
        STOP
      END IF ! ef       

      ALLOCATE(levels(il)%d(nx),STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot allocate memory!'
        STOP
      END IF ! ef       
  END SELECT ! im

  ALLOCATE(levels(il)%e(nx),STAT=ef) 
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot allocate memory!'
    STOP
  END IF ! ef

  IF ( esType == ES_TYPE_ESTIMATE ) THEN 
    ALLOCATE(levels(il)%p(nx),STAT=ef)
    IF ( ef /= 0 ) THEN 
      WRITE(*,*) 'ERROR - Cannot allocate memory!'
      STOP
    END IF ! ef    
  END IF ! esType

  END SUBROUTINE AllocateMemory