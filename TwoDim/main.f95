PROGRAM Advection_Diffusion_2D
	
	USE Initialization
	USE Grid_Levels, ONLY : AllocLevels
	USE Approx_Solution
	USE Order_Verification_Study

	IMPLICIT NONE

	INTEGER :: ll = 2
  
! =================================================================================== !
! Read inputs from namelist
! =================================================================================== !

	CALL ReadNameList()

	CALL AllocLevels(ll, 1, "c")

! =================================================================================== !
! Compute exact solution (or manufactured solution)
! =================================================================================== !

! =================================================================================== !
! Compute approximate solution
! =================================================================================== !

	CALL ApproxSolution(ll)

! =================================================================================== !
! Compute error norms
! =================================================================================== !

	CALL NormalOVS(ll)

END PROGRAM Advection_Diffusion_2D
