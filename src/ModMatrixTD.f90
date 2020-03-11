! ******************************************************************************
!  
! Purpose: Module with routines to solve tridiagonal linear systems (TDLS)
!
! Description: 
!   InvertMatrixTD    Invert TDLS
!   InvertMatrixTDP   Invert periodic TDLS 
!
! ******************************************************************************

  MODULE ModMatrixTD

  IMPLICIT NONE
  
  PRIVATE 
  PUBLIC :: CheckInvertMatrixTDx, & 
            InvertMatrixTD, & 
            InvertMatrixTDP

  CONTAINS

! ******************************************************************************
!  
! Purpose: Wrapper routine for checking of routines in this module.
! 
!   | b  c             | |   |   |  d  |
!   | a  b  c          | |   |   |  d  |
!   |      ...         | | x | = | ... |
!   |          a  b  c | |   |   |  d  |
!   |             a  b | |   |   |  d  |
!
! Description: Routine assumes values for a, b, c, and x, determines d by 
!   matrix-vector multiplication and then calls matrix inversion routines and 
!   computes error between computed and assumed x. 
!
! Input: 
!   n       Dimension of matrix
!
! Output: None.
!
! Notes: None.
!
! ******************************************************************************

  SUBROUTINE CheckInvertMatrixTDx(n)

  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n

  INTEGER :: i
  DOUBLE PRECISION :: e1
  DOUBLE PRECISION :: a(n),b(n),c(n),d(n),x(n),xe(n) 

! ==============================================================================  
! Set exact solution, initialize solution, and set matrix coefficients
! ==============================================================================  

  DO i = 1,n
    xe(i) = (-1.0D0)**i*DBLE(i)
  END DO ! i

! ==============================================================================  
! Check inversion of non-periodic matrix (with changes to coefficients)
! ==============================================================================  

! ------------------------------------------------------------------------------
! Initialize solution and set matrix coefficients
! ------------------------------------------------------------------------------

  DO i = 1,n
    x(i) = xe(i)
    a(i) =  1.0D0
    b(i) = -2.0D0
    c(i) =  1.0D0
  END DO ! i
    
! ------------------------------------------------------------------------------
! Compute right-hand side 
! ------------------------------------------------------------------------------

  d(1) = b(1)*x(1) + c(1)*x(2) 
  
  DO i = 2,n-1
    d(i) = a(i)*x(i-1) + b(i)*x(i) + c(i)*x(i+1) 
  END DO ! i

  d(n) = a(n)*x(n-1) + b(n)*x(n) 

! ------------------------------------------------------------------------------
! Compute solution and error 
! ------------------------------------------------------------------------------

  CALL InvertMatrixTD(n,a,b,c,d,x)

  e1 = 0.0D0
  
  DO i = 1,n
    e1 = e1 + ABS(x(i) - xe(i))
  END DO ! i
  
  e1 = e1/DBLE(n)
  
  WRITE(*,*) 'L1-norm of error = ',e1
  
! ==============================================================================  
! Check inversion of non-periodic matrix (without changes to coefficients)
! ==============================================================================  

  DO i = 1,n
    x(i) = xe(i)
    a(i) =  1.0D0
    b(i) = -2.0D0
    c(i) =  1.0D0
  END DO ! i
    
! ------------------------------------------------------------------------------
! Compute right-hand side (assuming non-periodic case)
! ------------------------------------------------------------------------------

  d(1) = b(1)*x(1) + c(1)*x(2) 
  
  DO i = 2,n-1
    d(i) = a(i)*x(i-1) + b(i)*x(i) + c(i)*x(i+1) 
  END DO ! i

  d(n) = a(n)*x(n-1) + b(n)*x(n) 

! ------------------------------------------------------------------------------
! Compute solution and error 
! ------------------------------------------------------------------------------

  CALL InvertMatrixTDL(n,a,b,c,d,x)

  e1 = 0.0D0
  
  DO i = 1,n
    e1 = e1 + ABS(x(i) - xe(i))
  END DO ! i
  
  e1 = e1/DBLE(n)
  
  WRITE(*,*) 'L1-norm of error = ',e1


! ==============================================================================  
! Check inversion of periodic matrix
! ==============================================================================  

  DO i = 1,n
    x(i) = xe(i)
    a(i) = -0.25D0
    b(i) =  1.0D0
    c(i) =  0.25D0
  END DO ! i
    
! ------------------------------------------------------------------------------
! Compute right-hand side (assuming periodic case)
! ------------------------------------------------------------------------------

  d(1) = b(1)*x(1) + c(1)*x(2) + a(1)*x(n)
  
  DO i = 2,n-1
    d(i) = a(i)*x(i-1) + b(i)*x(i) + c(i)*x(i+1) 
  END DO ! i

  d(n) = c(n)*x(1) + a(n)*x(n-1) + b(n)*x(n)

! ------------------------------------------------------------------------------
! Compute solution and error 
! ------------------------------------------------------------------------------

  CALL InvertMatrixTDP(n,a,b,c,d,x)

  e1 = 0.0D0
  
  DO i = 1,n
    e1 = e1 + ABS(x(i) - xe(i))
  END DO ! i
  
  e1 = e1/DBLE(n)
  
  WRITE(*,*) 'L1-norm of error = ',e1
  
  
  END SUBROUTINE CheckInvertMatrixTDx



! ******************************************************************************
!  
! Purpose: Invert tridiagonal linear system of the form
! 
!   | b  c             | |   |   |  d  |
!   | a  b  c          | |   |   |  d  |
!   |      ...         | | x | = | ... |
!   |          a  b  c | |   |   |  d  |
!   |             a  b | |   |   |  d  |
!
! Description: Implementation of Thomas algorithm.
!
! Input: 
!   n       Dimension of matrix
!   a       Coefficients along subdiagonal of matrix
!   b       Coefficients along diagonal of matrix
!   c       Coefficients along superdiagonal of matrix
!   d       Coefficients in right-hand side
!
! Output: 
!   x       Solution
!
! Notes:
!   1. b and d are changed
!   2. a(1) and c(n) are not used
! ******************************************************************************

  SUBROUTINE InvertMatrixTD(n,a,b,c,d,x)
  
  IMPLICIT NONE
  
  INTEGER, INTENT(IN) :: n
  DOUBLE PRECISION, INTENT(IN) :: a(n),c(n)
  DOUBLE PRECISION, INTENT(INOUT) :: b(n),d(n) 
  DOUBLE PRECISION, INTENT(OUT) :: x(n) 
  
  INTEGER :: i
  
  DO i = 2,n
    d(i) = d(i) - a(i)/b(i-1)*d(i-1)
    b(i) = b(i) - a(i)/b(i-1)*c(i-1)
  END DO ! i

  x(n) = d(n)/b(n)
  
  DO i = n-1,1,-1
    x(i) = (d(i)-c(i)*x(i+1))/b(i)
  END DO ! i

  END SUBROUTINE InvertMatrixTD
  
  
! ******************************************************************************
!  
! Purpose: Invert tridiagonal linear system of the form
! 
!   | b  c             | |   |   |  d  |
!   | a  b  c          | |   |   |  d  |
!   |      ...         | | x | = | ... |
!   |          a  b  c | |   |   |  d  |
!   |             a  b | |   |   |  d  |
!
!   WITHOUT CHANGING b and d, i.e., by using local copies.
!
! Description: Implementation of Thomas algorithm.
!
! Input: 
!   n       Dimension of matrix
!   a       Coefficients along subdiagonal of matrix
!   b       Coefficients along diagonal of matrix
!   c       Coefficients along superdiagonal of matrix
!   d       Coefficients in right-hand side
!
! Output: 
!   x       Solution
!
! Notes:
!   1. a(1) and c(n) are not used
!
! ******************************************************************************

  SUBROUTINE InvertMatrixTDL(n,a,b,c,d,x)
  
  IMPLICIT NONE
  
  INTEGER, INTENT(IN) :: n
  DOUBLE PRECISION, INTENT(IN) :: a(n),b(n),c(n),d(n)
  DOUBLE PRECISION, INTENT(OUT) :: x(n) 
  
  INTEGER :: i
  DOUBLE PRECISION :: bl(n),dl(n) ! Local copies
    
  bl(:) = b(:)
  dl(:) = d(:)
  
  DO i = 2,n
    dl(i) = dl(i) - a(i)/bl(i-1)*dl(i-1)
    bl(i) = bl(i) - a(i)/bl(i-1)*c(i-1)
  END DO ! i

  x(n) = dl(n)/bl(n)
  
  DO i = n-1,1,-1
    x(i) = (dl(i)-c(i)*x(i+1))/bl(i)
  END DO ! i

  END SUBROUTINE InvertMatrixTDL  
  
  
! ******************************************************************************
!  
! Purpose: Invert periodic tridiagonal linear system of the form
! 
!   | b  c           a | |   |   |  d  |
!   | a  b  c          | |   |   |  d  |
!   |      ...         | | x | = | ... |
!   |          a  b  c | |   |   |  d  |
!   | c           a  b | |   |   |  d  |
!
! Description: Implementation of Ahlberg-Nielsen-Walsh algorithm.
!
! Input: 
!   n       Dimension of matrix
!   a       Coefficients along subdiagonal of matrix
!   b       Coefficients along diagonal of matrix
!   c       Coefficients along superdiagonal of matrix
!   d       Coefficients in right-hand side
!
! Output: 
!   x       Solution
!
! Notes:
!   1. a(1) and c(n) are not used
! ******************************************************************************

  SUBROUTINE InvertMatrixTDP(n,a,b,c,d,x)
  
  IMPLICIT NONE
  
  INTEGER, INTENT(IN) :: n
  DOUBLE PRECISION, INTENT(IN) :: a(n),b(n),c(n),d(n)
  DOUBLE PRECISION, INTENT(OUT) :: x(n) 
  
  DOUBLE PRECISION :: h(n-1),q(n-1),s(n-1)

  CALL InvertMatrixTDL(n-1,a(1:n-1),b(1:n-1),c(1:n-1),d(1:n-1),q)

  h(:)   = 0.0D0
  h(1)   = a(1)
  h(n-1) = c(n-1)
  
  CALL InvertMatrixTDL(n-1,a(1:n-1),b(1:n-1),c(1:n-1),h,s)

  x(n) = (d(n) - c(n)*q(1) - a(n)*q(n-1))/(b(n) - c(n)*s(1) - a(n)*s(n-1))
  
  x(1:n-1) = q(1:n-1) - x(n)*s(1:n-1) 

  END SUBROUTINE InvertMatrixTDP  
  
  
  
  END MODULE ModMatrixTD
  
! ******************************************************************************
! 
! RCS Revision history:
!
!   $Log$
! ******************************************************************************
  