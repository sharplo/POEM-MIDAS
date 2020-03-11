
  SUBROUTINE InitializeApproxSolution(il)
  
  USE ModData
  USE ModES
  USE ModGlobal
  USE ModMS
  USE ModUserInput
    
  IMPLICIT NONE
  
  INTEGER, INTENT(IN) :: il

! TEMPORARY
!  CHARACTER(FILE_NAME_LEN_MAX) :: fileName  
!  INTEGER :: ef
! END TEMPORARY

  INTEGER :: ix
      
! TEMPORARY      
!   WRITE(fileName,'(A,I2.2,A)') 'init-pgf-',il,'.dat'
! 
!   OPEN(IF_PGF_INIT,FILE=TRIM(fileName),FORM='FORMATTED',IOSTAT=ef)
!   IF ( ef /= 0 ) THEN 
!     WRITE(*,*) 'ERROR - Cannot open file.'
!     STOP
!   END IF ! ef
! 
!   WRITE(IF_PGF_INIT,*) 'a b'   
! END TEMPORARY
      
  SELECT CASE ( ovsType )
    CASE ( OVS_TYPE_MES )
      DO ix = 1,levels(il)%nx
        levels(il)%u(ix) = GetES(levels(il)%cfl,levels(il)%dx,levels(il)%dt, & 
                                 levels(il)%x(ix),0.0D0)
      END DO ! nx    
    CASE ( OVS_TYPE_MMS )    
      DO ix = 1,levels(il)%nx
        levels(il)%u(ix) = GetMS(levels(il)%x(ix),0.0D0)
      END DO ! nx
    CASE DEFAULT
      WRITE(*,*) 'ERROR - Reached default!'
      STOP
  END SELECT ! ovsType

! TEMPORARY
!   DO ix = 1,levels(il)%nx
!     WRITE(IF_PGF_INIT,*) levels(il)%x(ix),levels(il)%u(ix)
!   END DO ! nx
! 
!   CLOSE(IF_PGF_INIT,IOSTAT=ef)
!   IF ( ef /= 0 ) THEN 
!     WRITE(*,*) 'ERROR - Cannot close file.'
!     STOP
!   END IF ! ef 
! END TEMPORARY

  END SUBROUTINE InitializeApproxSolution