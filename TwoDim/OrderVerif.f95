MODULE Order_Verification_Study

	USE Data_Structure
	USE Input_Output, ONLY: ReadField, PlotLine
	USE Measurements

CONTAINS

	SUBROUTINE NormalOVS()

		IMPLICIT NONE

		REAL, ALLOCATABLE :: appSol(:,:), exSol(:,:)
		REAL :: dx, dt, disc(5), discErr(4,ngl), discLoc(2,ngl)
		INTEGER :: ef, i, nx, ny
		CHARACTER(LEN=20) :: fileName
		CHARACTER(LEN=10) :: axes(2), label3(3)

		DO i = 1, ngl

			dx = gl(i)%sl(1)%dx
			dt = gl(i)%sl(1)%dt
			nx = gl(i)%sl(1)%nx
			ny = gl(i)%sl(1)%ny

			WRITE(*,"(A,1X,I2)") "Refinement level", i
			
			WRITE(fileName,"(A,I0.2,A)") "appSol-", i, "-1.dat"
			CALL ReadField(1, fileName, appSol)

			WRITE(fileName,"(A,I0.2,A)") "exSol-", i, "-1.dat"
			CALL ReadField(2, fileName, exSol)

			disc(:) = ErrorNorms(appSol(1+halo:nx+halo, 1+halo:ny+halo), exSol, .FALSE.)

			WRITE(*,"(3(A,1X,E13.6,1X))") &
				"L1 =", disc(1), "L2 =", disc(2), "L8 =", disc(3)

			SELECT CASE(refine)
			CASE ("c")
				discErr(1,i) = LOG10(dx)
			CASE ("t")
				discErr(1,i) = LOG10(dt)
			END SELECT
			discErr(2,i) = LOG10(disc(1))
			discErr(3,i) = LOG10(disc(2))
			discErr(4,i) = LOG10(disc(3))
			discLoc(1,i) = disc(4)/nx
			discLoc(2,i) = disc(5)/ny
			
			WRITE(*,"(A)")

		END DO

		SELECT CASE(refine)
		CASE ("c")
			axes(1) = "log(dx)"
		CASE ("t")
			axes(1) = "log(dt)"
		END SELECT
		axes(2) = "log(error)"
		label3(1) = "L1"; label3(2) = "L2"; label3(3) = "L8"
		CALL PlotLine(3, "discErr.dat", "", axes, label3, discErr)
		axes(1) = "x"; axes(2) = "y"
		label3(1) = "L8"
		CALL PlotLine(4, "discLoc.dat", "", axes, label3, discLoc)

	END SUBROUTINE NormalOVS

END MODULE Order_Verification_Study
