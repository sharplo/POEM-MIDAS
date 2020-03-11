
  SUBROUTINE DeallocateMemory(il)
  
  USE ModData
  USE ModUserInput
  
  IMPLICIT NONE
  
  INTEGER, INTENT(IN) :: il
  
  INTEGER :: ef

  DEALLOCATE(levels(il)%x,STAT=ef)
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot deallocate memory!'
    STOP
  END IF ! ef
  
  DEALLOCATE(levels(il)%u,STAT=ef) 
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot deallocate memory!'
    STOP
  END IF ! ef

  DEALLOCATE(levels(il)%un,STAT=ef) 
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot deallocate memory!'
    STOP
  END IF ! ef

  SELECT CASE ( im )
    CASE ( ADVEC_EQ_RK2_U2 )
      DEALLOCATE(levels(il)%rhs,STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot deallocate memory!'
        STOP
      END IF ! ef
    CASE ( ADVEC_EQ_RK4_C2 )
      DEALLOCATE(levels(il)%rhs,STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot deallocate memory!'
        STOP
      END IF ! ef

      DEALLOCATE(levels(il)%rhsSum,STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot deallocate memory!'
        STOP
      END IF ! ef
    CASE ( ADVEC_EQ_BTCS )
      DEALLOCATE(levels(il)%a,STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot allocate memory!'
        STOP
      END IF ! ef       

      DEALLOCATE(levels(il)%b,STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot allocate memory!'
        STOP
      END IF ! ef       

      DEALLOCATE(levels(il)%c,STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot allocate memory!'
        STOP
      END IF ! ef

      DEALLOCATE(levels(il)%d,STAT=ef)
      IF ( ef /= 0 ) THEN 
        WRITE(*,*) 'ERROR - Cannot allocate memory!'
        STOP
      END IF ! ef
  END SELECT ! im
  
  DEALLOCATE(levels(il)%e,STAT=ef) 
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot allocate memory!'
    STOP
  END IF ! ef 

  IF ( esType == ES_TYPE_ESTIMATE ) THEN 
    DEALLOCATE(levels(il)%p,STAT=ef)
    IF ( ef /= 0 ) THEN 
      WRITE(*,*) 'ERROR - Cannot deallocate memory!'
      STOP
    END IF ! ef    
  END IF ! esType

  END SUBROUTINE DeallocateMemory