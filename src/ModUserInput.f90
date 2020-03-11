
  MODULE ModUserInput
  
  USE ModGlobal
  
  IMPLICIT NONE

  INTEGER :: im ! Method
  INTEGER :: nl ! Number of refinement levels
  INTEGER :: nt1 ! Number of time steps on coarsest grid
  INTEGER :: nx1 ! Number of grid points on coarsest grid
  DOUBLE PRECISION :: xl,xr ! Solution domain boundaries
  
  DOUBLE PRECISION :: dtodl ! Distance travelled over domain length
  DOUBLE PRECISION :: tf ! Final time
  DOUBLE PRECISION :: cfl1,dino1 ! CFL and d on coarsest grid  
  DOUBLE PRECISION :: rdt,rdx ! Refinement ratios
  
  INTEGER :: esType
  INTEGER :: ovsType
  DOUBLE PRECISION :: kMS,oMS ! Spatial and temporal frequencies in MS

  INTEGER :: ntmax
  DOUBLE PRECISION :: tol

  NAMELIST / userInputNML / cfl1,dino1, &
                            dtodl, & 
                            esType, &  
                            im, & 
                            kMS,oMS, & 
                            nl,ntmax,nt1,nx1, &
                            ovsType, & 
                            rdt,rdx, &  
                            tf, & 
                            tol, & 
                            xl,xr

! ******************************************************************************
! Contained routines
! ****************************************************************************** 

  CONTAINS 
  
  
! ==============================================================================
! Check user input
! ==============================================================================

  SUBROUTINE CheckUserInput

  USE ModInterfaces

  CALL SnapToPi(xl)  
  CALL SnapToPi(xr)
  
  IF ( (FloatEqual(rdt,1.0D0) .EQV. .TRUE.) .AND. & 
       (FloatEqual(rdx,1.0D0) .EQV. .TRUE.) ) THEN 
    WRITE(*,*) 'ERROR - Invalid input for rdt and rdx!'
    STOP
  END IF ! rdx

  IF ( GetEquationType(im) /= ADVEC_DIFF_EQ ) THEN
    IF ( dino1 > 0.0D0 ) THEN  
      WRITE(*,*) 'WARNING - Input for dino1 set to zero!'
      dino1 = 0.0D0
    END IF ! dino1
  ELSE 
    IF ( ovsType == OVS_TYPE_MES ) THEN
      IF ( dino1 > 0.0D0 ) THEN 
        WRITE(*,*) 'ERROR - MES only coded for dino1 set to zero!'
        STOP
      END IF ! dino1
    END IF ! ovsType 
  END IF ! GetEquationType  
  
  IF ( esType == ES_TYPE_ESTIMATE ) THEN
    IF ( FloatEqual(rdx,1.0D0) .EQV. .FALSE. ) THEN 
      WRITE(*,*) 'ERROR - Error estimation not available with x-refinement!'
      STOP
    END IF ! rdx
  END IF ! esType 
  
  END SUBROUTINE CheckUserInput  
  
  
! ==============================================================================
! Initialize user input
! ==============================================================================

  SUBROUTINE InitUserInput

  im = CRAZY_VALUE_INT
  
  nt1 = CRAZY_VALUE_INT
  nx1 = CRAZY_VALUE_INT
  
  xl = DBLE(CRAZY_VALUE_INT)
  xr = DBLE(CRAZY_VALUE_INT)
  
  dtodl = CRAZY_VALUE_INT
  
  tf = DBLE(CRAZY_VALUE_INT)
  
  cfl1  = DBLE(CRAZY_VALUE_INT)
  dino1 = DBLE(CRAZY_VALUE_INT)
  
  rdt = DBLE(CRAZY_VALUE_INT)
  rdx = DBLE(CRAZY_VALUE_INT)
  
  ovsType = OVS_TYPE_MMS 
  esType  = ES_TYPE_COMPUTE 
  
  kMS = DBLE(CRAZY_VALUE_INT)
  oMS = DBLE(CRAZY_VALUE_INT)
  
  ntmax = 1E7
  tol = 1.0D-5
  
  END SUBROUTINE InitUserInput  
  
  
! ==============================================================================
! Read user input
! ==============================================================================

  SUBROUTINE ReadUserInput

  USE ModGlobal

  INTEGER :: ef
   
  OPEN(IF_USER_INPUT,FILE='in.txt',FORM='FORMATTED',STATUS='UNKNOWN',IOSTAT=ef)
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot open file!'
    STOP
  END IF ! ef

  READ(IF_USER_INPUT,NML=userInputNML,IOSTAT=ef)
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot read namelist!'
    STOP
  END IF ! ef

  CLOSE(IF_USER_INPUT,IOSTAT=ef)
  IF ( ef /= 0 ) THEN 
    WRITE(*,*) 'ERROR - Cannot close file!'
    STOP
  END IF ! ef
  
  END SUBROUTINE ReadUserInput  


  END MODULE ModUserInput
  