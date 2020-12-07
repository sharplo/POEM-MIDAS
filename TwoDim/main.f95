PROGRAM Advection_Diffusion_2D
	
	USE Initialization
	USE Order_Verification_Study
	USE Prepare_Solutions

! =================================================================================== !
! Initialization
! =================================================================================== !

	CALL InitStudy()

! =================================================================================== !
! Compute exact solutions and approximate solutions of all refinement levels
! =================================================================================== !

	CALL PrepareSolutions()

! =================================================================================== !
! Perform order verification study
! =================================================================================== !

	CALL NormalOVS()

END PROGRAM Advection_Diffusion_2D
