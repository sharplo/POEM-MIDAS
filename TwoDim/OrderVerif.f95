MODULE Order_Verification_Study

	USE Input_Output
	USE Measurements
	USE Grid_Levels, ONLY : gl

CONTAINS

	SUBROUTINE NormalOVS(igl)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: igl

		REAL, ALLOCATABLE :: appSol(:,:), exSol(:,:)
		REAL :: dx, disc(5), discErr(4,igl), discLoc(2,igl)
		INTEGER :: ef, i
		CHARACTER(LEN=20) :: fileName
		CHARACTER(LEN=10) :: axes(2), label3(3)

		DO i = 1, igl

			dx = gl(i)%sl(1)%dx

			WRITE(*,"(A,1X,I2)") "Refinement level", i
			
			WRITE(fileName,"(A,I0.2,A)") "appSol-", i, "-1.dat"
			CALL ReadField(1, fileName, appSol)

			WRITE(fileName,"(A,I0.2,A)") "exSol-", i, "-1.dat"
			CALL ReadField(2, fileName, exSol)

			disc(:) = ErrorNorms(appSol, exSol, .FALSE.)

			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"L1 =", disc(1), "L2 =", disc(2), "L8 =", disc(3)

			discErr(1,i) = LOG10(dx)
			discErr(2,i) = LOG10(disc(1))
			discErr(3,i) = LOG10(disc(2))
			discErr(4,i) = LOG10(disc(3))
			discLoc(1,i) = disc(4)
			discLoc(2,i) = disc(5)
			
			WRITE(*,"(A)")

		END DO

		axes(1) = "log(dx)"; axes(2) = "log(error)"
		label3(1) = "L1"; label3(2) = "L2"; label3(3) = "L8"
		CALL PlotFigure(3, "discErr.dat", "", axes, label3, discErr)
		axes(1) = "nx"; axes(2) = "ny"
		CALL WriteField(4, "discLoc.dat", "", axes, discLoc)



	END SUBROUTINE NormalOVS

END MODULE Order_Verification_Study
