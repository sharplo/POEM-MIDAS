PROGRAM Advection_Diffusion_2D
	
	USE Initialization
	USE Order_Verification_Study
	USE Prepare_Solutions

	IMPLICIT NONE

	INTEGER :: pt
	CHARACTER(LEN=3), ALLOCATABLE :: sub(:)

! =================================================================================== !
! Initialization
! =================================================================================== !

	WRITE(*,"(A)") "Initialization"
	WRITE(*,"(A)") "--------------------------------------------------------------------"
	CALL InitStudy(pt, sub)

! =================================================================================== !
! Compute Exact Solution and Approximate Solution on All Refinement Levels
! =================================================================================== !

	WRITE(*,"(A)") "Compute Exact Solutions and Approximate Solutions"
	WRITE(*,"(A)") "--------------------------------------------------------------------"
	CALL PrepareSolutions()

! =================================================================================== !
! Perform Code Verification
! =================================================================================== !

	WRITE(*,"(A)") "Perform Code Verification"
	WRITE(*,"(A)") "--------------------------------------------------------------------"
	CALL CodeVerif(pt)

! =================================================================================== !
! Perform Solution Verification
! =================================================================================== !

	WRITE(*,"(A)") "Perform Solution Verification"
	WRITE(*,"(A)") "--------------------------------------------------------------------"
	CALL SolutionVerif(pt, sub)

END PROGRAM Advection_Diffusion_2D
