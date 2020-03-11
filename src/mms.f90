! ******************************************************************************  
! Program for MMS studies of full approximations
! ******************************************************************************  
  
  PROGRAM mms
  
  USE ModData
  USE ModGlobal
  USE ModInterfaces
  USE ModMS
  USE ModUserInput
  
  IMPLICIT NONE
  
  CHARACTER(FILE_NAME_LEN_MAX) :: fileName
  INTEGER :: ef,il,ix
  DOUBLE PRECISION :: term

! ******************************************************************************  
! Initialize
! ******************************************************************************  
  
  pi = 4.0D0*ATAN(1.0D0)
  
! ******************************************************************************  
! Write header
! ******************************************************************************  
    
  WRITE(*,*) ' '
  WRITE(*,*) ' ************************************** '
  WRITE(*,*) '           Program for MMS of           ' 
  WRITE(*,*) '         full approximations of         '
  WRITE(*,*) '      advection-diffusion equation      '
  WRITE(*,*) ' '
  WRITE(*,*) '           Andreas Haselbacher          '
  WRITE(*,*) ' '
  WRITE(*,*) '       Version 1.3, March 4, 2020       '
  WRITE(*,*) ' ************************************** '      
  WRITE(*,*) ' '    
  
! ******************************************************************************  
! Get input
! ******************************************************************************  
        
  CALL InitUserInput
  CALL ReadUserInput
  CALL CheckUserInput
        
  ALLOCATE(levels(nl),STAT=ef)
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot allocate memory!'
    STOP
  END IF ! ef      
                      
! ******************************************************************************  
! Part 1: Compute approximate solution 
! ******************************************************************************  

  WRITE(*,*) ' '       
  WRITE(*,*) ' ******************************* '     
  WRITE(*,*) ' Computing approximate solutions '
  WRITE(*,*) ' ******************************* '     
                                      
  DO il = 1,nl
    levels(il)%cfl  = cfl1*(rdt/rdx)**(il-1)
    levels(il)%dino = dino1*(rdt/rdx**2)**(il-1)

    levels(il)%nx = NINT((nx1-1)/DBLE(rdx)**(il-1)) + 1
    levels(il)%nx = levels(il)%nx - 1 ! Because of periodicity
    levels(il)%dx = (xr-xl)/DBLE(levels(il)%nx)

! OLD 
    levels(il)%nt = NINT(nt1/DBLE(rdt)**(il-1))
! NEW 
!    levels(il)%nt = NINT(dtodl*levels(il)%nx/levels(il)%cfl)
! NEW 2
!    levels(il)%nt = tf/(levels(il)%cfl*levels(il)%dx) ! assumes a=1
    
!    WRITE(*,*) levels(il)%nt
    
    IF ( levels(il)%nt == 0 ) THEN 
      WRITE(*,*) 'ERROR - Number of time steps = 0!'
      WRITE(*,*) '        Increase dtodl, increase nx1, or decrease cfl1!'
      STOP
    END IF ! levels
    
    levels(il)%nt = MAX(levels(il)%nt,1)   
    levels(il)%dt = tf/DBLE(levels(il)%nt)            
            
    WRITE(*,*) ' '
    WRITE(*,'(1X,A,1X,I2,1X,A)') '*** Level',il,'***'
    WRITE(*,'(1X,A,I6,2X,A,I8,4(2X,A,E13.6))') & 
      'nx=',levels(il)%nx,'nt=',levels(il)%nt,'dx=',levels(il)%dx, & 
      'dt=',levels(il)%dt,'cfl=',levels(il)%cfl,'dino=',levels(il)%dino
  
! ==============================================================================  
!   Open level-dependent files
! ==============================================================================  

    WRITE(fileName,'(A,I2.2,A)') 'approx-pgf-',il,'.dat'

    OPEN(IF_PGF_APPROX,FILE=TRIM(fileName),FORM='FORMATTED',IOSTAT=ef)
    IF ( ef /= 0 ) THEN 
      WRITE(*,*) 'ERROR - Cannot open file.'
      STOP
    END IF ! ef

    WRITE(IF_PGF_APPROX,*) 'a b'       
  
! ==============================================================================  
!   Allocate memory, generate grid, initialize solution
! ==============================================================================  
  
    CALL AllocateMemory(il)

    DO ix = 1,levels(il)%nx
      levels(il)%x(ix) = xl + (ix-1)/DBLE(levels(il)%nx)*(xr-xl)
    END DO ! ix

    CALL InitializeApproxSolution(il)

! ==============================================================================  
!   Compute approximate result and error norms
! ==============================================================================  

    CALL ComputeApproxSolution(il)
    CALL WriteApproxSolution(il)

! ==============================================================================  
!   Close level-dependent files 
! ==============================================================================  

    CLOSE(IF_PGF_APPROX,IOSTAT=ef)
    IF ( ef /= 0 ) THEN 
      WRITE(*,*) 'ERROR - Cannot close file.'
      STOP
    END IF ! ef 
  END DO ! il

  WRITE(*,*) ' '    
  WRITE(*,*) 'Approximate solutions written to: approx-pgf-nn.dat'

! ******************************************************************************  
! Part 2: Determine exact solutions
! ******************************************************************************  
            
  SELECT CASE ( esType )
            
! ==============================================================================  
!   Compute exact solution
! ==============================================================================  

    CASE ( ES_TYPE_COMPUTE )          
            
      WRITE(*,*) ' '       
      WRITE(*,*) ' ************************* '     
      WRITE(*,*) ' Computing exact solutions '
      WRITE(*,*) ' ************************* '     
      WRITE(*,*) ' '
                   
      DO il = 1,nl
        WRITE(*,'(1X,A,1X,I2,1X,A)') '*** Level',il,'***'
  
! ------------------------------------------------------------------------------  
!       Open level-dependent files 
! ------------------------------------------------------------------------------  

        WRITE(fileName,'(A,I2.2,A)') 'exact-pgf-',il,'.dat'

        OPEN(IF_PGF_EXACT,FILE=TRIM(fileName),FORM='FORMATTED',IOSTAT=ef)
        IF ( ef /= 0 ) THEN 
          WRITE(*,*) 'ERROR - Cannot open file.'
          STOP
        END IF ! ef

        WRITE(IF_PGF_EXACT,*) 'a b'   
    
! ------------------------------------------------------------------------------  
!       Compute exact solution 
! ------------------------------------------------------------------------------  

        CALL ComputeExactSolution(il)
        CALL WriteExactSolution(il)

! ------------------------------------------------------------------------------  
!       Close level-dependent files
! ------------------------------------------------------------------------------  

        CLOSE(IF_PGF_EXACT,IOSTAT=ef)
        IF ( ef /= 0 ) THEN 
          WRITE(*,*) 'ERROR - Cannot close file.'
          STOP
        END IF ! ef
      END DO ! il

! ==============================================================================  
!   Estimate exact solution
! ==============================================================================  

    CASE ( ES_TYPE_ESTIMATE )

      WRITE(*,*) ' '       
      WRITE(*,*) ' ********************************** '     
      WRITE(*,*) ' Estimating local order of accuracy '
      WRITE(*,*) ' ********************************** '     

      IF ( FloatEqual(rdx,1.0D0) .EQV. .TRUE. ) THEN ! Only for time-refinement 

! ------------------------------------------------------------------------------  
!       Estimate local order of accuracy
! ------------------------------------------------------------------------------  

! ----- Open level-dependent files ---------------------------------------------
  
        WRITE(fileName,'(A,I2.2,A)') 'order-pgf-',nl,'.dat'

        OPEN(IF_PGF_ORDER,FILE=TRIM(fileName),FORM='FORMATTED',IOSTAT=ef)
        IF ( ef /= 0 ) THEN 
          WRITE(*,*) 'ERROR - Cannot open file.'
          STOP
        END IF ! ef

        WRITE(IF_PGF_ORDER,*) 'a b'        

! ----- Estimate order of accuracy ---------------------------------------------
   
        DO ix = 1,levels(nl)%nx
          term = (levels(nl  )%u(ix) - levels(nl-1)%u(ix))/ & 
                 (levels(nl-1)%u(ix) - levels(nl-2)%u(ix))

          IF ( term > 0.0D0 ) THEN 
            levels(nl)%p(ix) = LOG10(term)/LOG10(rdt)        
            levels(nl)%p(ix) = MAX(MIN(levels(nl)%p(ix),2.5D0),0.5D0)
          ELSE 
            levels(nl)%p(ix) = 0.5D0
          END IF ! term

          WRITE(IF_PGF_ORDER,*) levels(nl)%x(ix),levels(nl)%p(ix)
        END DO ! ix 

! ----- Close level-dependent files --------------------------------------------
        
        CLOSE(IF_PGF_ORDER,IOSTAT=ef)
        IF ( ef /= 0 ) THEN 
          WRITE(*,*) 'ERROR - Cannot close file.'
          STOP
        END IF ! ef 
     
        WRITE(*,*) ' '    
        WRITE(*,*) 'Order written to: '//TRIM(fileName)
      ELSE 
        WRITE(*,*) 'ERROR - Error estimation not available with x-refinement!'
        STOP 
      END IF ! rdt

      WRITE(*,*) ' '       
      WRITE(*,*) ' ************************** '     
      WRITE(*,*) ' Estimating exact solutions '
      WRITE(*,*) ' ************************** '     
      WRITE(*,*) ' '       

! ------------------------------------------------------------------------------  
!     Estimate exact solutions
! ------------------------------------------------------------------------------  
    
      DO il = 1,nl
        WRITE(*,'(1X,A,1X,I2,1X,A)') '*** Level',il,'***'

! ----- Open level-dependent files ---------------------------------------------

        WRITE(fileName,'(A,I2.2,A)') 'exact-pgf-',il,'.dat'

        OPEN(IF_PGF_EXACT,FILE=TRIM(fileName),FORM='FORMATTED',IOSTAT=ef)
        IF ( ef /= 0 ) THEN 
          WRITE(*,*) 'ERROR - Cannot open file.'
          STOP
        END IF ! ef

        WRITE(IF_PGF_EXACT,*) 'a b'   

! ----- Estimate exact solutions -----------------------------------------------

        DO ix = 1,levels(nl)%nx
          levels(il)%ue(ix) & 
            = (levels(nl)%u(ix) - rdt**levels(nl)%p(ix)*levels(nl-1)%u(ix))/ & 
              (1.0D0 - rdt**levels(nl)%p(ix))
        END DO ! ix

        CALL WriteExactSolution(il)

! ----- Close level-dependent files --------------------------------------------

        CLOSE(IF_PGF_EXACT,IOSTAT=ef)
        IF ( ef /= 0 ) THEN 
          WRITE(*,*) 'ERROR - Cannot close file.'
          STOP
        END IF ! ef
      END DO ! il
    
! ==============================================================================  
!   Default
! ==============================================================================  
    
    CASE DEFAULT 
      WRITE(*,*) 'ERROR - Reached default!'
      STOP
  END SELECT ! esType

  WRITE(*,*) ' '
  WRITE(*,*) 'Exact solutions written to: exact-pgf-nn.dat'


! ******************************************************************************  
! Open level-independent files 
! ******************************************************************************  

  OPEN(IF_PGF_NORMS,FILE='norms-pgf.dat',FORM='FORMATTED',IOSTAT=ef)
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot open file.'
    STOP
  END IF ! ef

  WRITE(IF_PGF_NORMS,*) 'a b c d'      

  OPEN(IF_PGF_SLOPES,FILE='slopes-pgf.dat',FORM='FORMATTED',IOSTAT=ef)
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot open file.'
    STOP
  END IF ! ef

  WRITE(IF_PGF_SLOPES,*) 'a b c d'     

! ******************************************************************************  
! Part 3: Compute errors and orders
! ******************************************************************************  
            
  WRITE(*,*) ' '       
  WRITE(*,*) ' ********************************************** '     
  WRITE(*,*) ' Computing errors and global orders of accuracy '
  WRITE(*,*) ' ********************************************** '     
                   
  DO il = 1,nl  
    WRITE(*,*) ' '
    WRITE(*,'(1X,A,1X,I2,1X,A)') '*** Level',il,'***'
    WRITE(*,'(1X,A,I6,2X,A,I8,4(2X,A,E13.6))') & 
      'nx=',levels(il)%nx,'nt=',levels(il)%nt,'dx=',levels(il)%dx, & 
      'dt=',levels(il)%dt,'cfl=',levels(il)%cfl,'dino=',levels(il)%dino
  
! ==============================================================================  
!   Open level-dependent files 
! ==============================================================================  
  
    WRITE(fileName,'(A,I2.2,A)') 'error-pgf-',il,'.dat'

    OPEN(IF_PGF_ERROR,FILE=TRIM(fileName),FORM='FORMATTED',IOSTAT=ef)
    IF ( ef /= 0 ) THEN 
      WRITE(*,*) 'ERROR - Cannot open file.'
      STOP
    END IF ! ef

    WRITE(IF_PGF_ERROR,*) 'a b'     
  
! ==============================================================================  
!   Compute errors and norms
! ==============================================================================  

    CALL ComputeErrorNorms(il)

! ==============================================================================  
!   Write results to files
! ==============================================================================  

    IF ( rdx < 1.0D0 ) THEN 
      WRITE(*,'(1X,A,F7.3,3(2X,A,E10.3,2X,A,F7.3))') & 
        'log(dx)=',LOG10(levels(il)%dx), & 
        'L1=',levels(il)%l1,'log(L1)=',LOG10(levels(il)%l1), & 
        'L2=',levels(il)%l2,'log(L2)=',LOG10(levels(il)%l2), & 
        'L8=',levels(il)%l8,'log(L8)=',LOG10(levels(il)%l8)    

      WRITE(IF_PGF_NORMS,'(4(1X,F7.3))') LOG10(levels(il)%dx), & 
                                         LOG10(levels(il)%l1), & 
                                         LOG10(levels(il)%l2), & 
                                         LOG10(levels(il)%l8)
    ELSE 
      WRITE(*,'(1X,A,F7.3,3(2X,A,E10.3,2X,A,F7.3))') & 
        'log(dt)=',LOG10(levels(il)%dt), & 
        'L1=',levels(il)%l1,'log(L1)=',LOG10(levels(il)%l1), & 
        'L2=',levels(il)%l2,'log(L2)=',LOG10(levels(il)%l2), & 
        'L8=',levels(il)%l8,'log(L8)=',LOG10(levels(il)%l8)    

      WRITE(IF_PGF_NORMS,'(4(1X,F7.3))') LOG10(levels(il)%dt), & 
                                         LOG10(levels(il)%l1), &
                                         LOG10(levels(il)%l2), &
                                         LOG10(levels(il)%l8)    
    END IF ! rdx

    IF ( il > 1 ) THEN
      IF ( rdx < 1.0D0 ) THEN  
        WRITE(IF_PGF_SLOPES,'(4(1X,F7.3))') & 
          LOG10(levels(il)%dx), & 
          (LOG10(levels(il)%l1)-LOG10(levels(il-1)%l1))/ & 
          (LOG10(levels(il)%dx)-LOG10(levels(il-1)%dx)), & 
          (LOG10(levels(il)%l2)-LOG10(levels(il-1)%l2))/ & 
          (LOG10(levels(il)%dx)-LOG10(levels(il-1)%dx)), &  
          (LOG10(levels(il)%l8)-LOG10(levels(il-1)%l8))/ & 
          (LOG10(levels(il)%dx)-LOG10(levels(il-1)%dx))        
      ELSE 
        WRITE(IF_PGF_SLOPES,'(4(1X,F7.3))') & 
          LOG10(levels(il)%dt), & 
          (LOG10(levels(il)%l1)-LOG10(levels(il-1)%l1))/ & 
          (LOG10(levels(il)%dt)-LOG10(levels(il-1)%dt)), & 
          (LOG10(levels(il)%l2)-LOG10(levels(il-1)%l2))/ & 
          (LOG10(levels(il)%dt)-LOG10(levels(il-1)%dt)), &  
          (LOG10(levels(il)%l8)-LOG10(levels(il-1)%l8))/ & 
          (LOG10(levels(il)%dt)-LOG10(levels(il-1)%dt))                
      END IF ! rdx
    END IF ! il

! ==============================================================================  
!   Close level-dependent files
! ==============================================================================  
    
    CLOSE(IF_PGF_ERROR,IOSTAT=ef)
    IF ( ef /= 0 ) THEN 
      WRITE(*,*) 'ERROR - Cannot close file.'
      STOP
    END IF ! ef      
      
  END DO ! il

  WRITE(*,*) ' '
  WRITE(*,*) 'Errors written to: error-pgf-nn.dat'  
  
! ******************************************************************************  
! Close level-independent files 
! ******************************************************************************  

  CLOSE(IF_PGF_NORMS,IOSTAT=ef)
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot close file.'
    STOP
  END IF ! ef

  CLOSE(IF_PGF_SLOPES,IOSTAT=ef)
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot close file.'
    STOP
  END IF ! ef
  
  WRITE(*,*) ' '
  WRITE(*,*) 'Norms written to:  norms-pgf.dat'
  WRITE(*,*) 'Slopes written to: slopes-pgf.dat'
  WRITE(*,*) ' '
  
  END PROGRAM mms
  