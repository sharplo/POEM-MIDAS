MODULE Order_Verification_Study

	USE Data_Structure
	USE Estimated_Exact_Solution
	USE Input_Output, ONLY: LevelInfo, PlotLine
	USE Measurements

CONTAINS

	SUBROUTINE CodeVerif(pt)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: pt

		REAL :: dx, dt, app_ex(5), app_ex_DE(4,pt), app_ex_Loc(2,pt)
		INTEGER :: i, nx, ny
		CHARACTER(LEN=20) :: fileName
		CHARACTER(LEN=10) :: axes(2), label3(3)

		DO i = 1, pt

			CALL LevelInfo(i, 1)

			dx = gl(i)%sl(1)%dx
			dt = gl(i)%sl(1)%dt
			nx = gl(i)%sl(1)%nx
			ny = gl(i)%sl(1)%ny

			app_ex(:) = ErrorNorms(gl(i)%sl(1)%appSol, gl(i)%sl(1)%exSol, .FALSE.)

			SELECT CASE(refine)
			CASE ("t")
				app_ex_DE(1,i) = LOG10(dt)
			CASE ("c")
				app_ex_DE(1,i) = LOG10(dx)
			END SELECT
			app_ex_DE(2,i) = LOG10(app_ex(1))
			app_ex_DE(3,i) = LOG10(app_ex(2))
			app_ex_DE(4,i) = LOG10(app_ex(3))
			app_ex_Loc(1,i) = app_ex(4)/nx
			app_ex_Loc(2,i) = app_ex(5)/ny
			
			WRITE(*,"(A,1X,3(A,1X,E13.6,1X))") &
				"app_ex:", "L1 =", app_ex(1), "L2 =", app_ex(2), "L8 =", app_ex(3)

			WRITE(*,"(A)")

		END DO

		SELECT CASE(refine)
		CASE ("t")
			axes(1) = "log(dt)"
		CASE ("c")
			axes(1) = "log(dx)"
		END SELECT
		axes(2) = "log(error)"
		label3(1) = "L1"; label3(2) = "L2"; label3(3) = "L8"
		CALL PlotLine(3, "app_ex_DE.dat", "appSol,exSol", axes, label3, app_ex_DE)
		axes(1) = "x"; axes(2) = "y"
		label3(1) = "L8"
		CALL PlotLine(4, "app_ex_Loc.dat", "appSol,exSol", axes, label3, app_ex_Loc)

	END SUBROUTINE CodeVerif

	SUBROUTINE SolutionVerif(pt, sub)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: pt
		CHARACTER(LEN=3), INTENT(IN) :: sub(:)

		REAL, ALLOCATABLE :: phi_es(:,:), coef(:,:,:), exSol(:,:), appSol(:,:)
		REAL :: dx, dt, es_ex(5), es_ex_DE(4,pt), app_es(5), app_es_DE(4,pt), &
			cNorm(nc+1,pt)
		INTEGER :: ef, i, j, k, jj, kk, nx, ny, nsx, nsy, sx, sy
		CHARACTER(LEN=25) :: fileName, title
		CHARACTER(LEN=10) :: axes(2), label3(3), labelnc(nc)
		CHARACTER :: cName

		DO i = 1, pt

			CALL LevelInfo(i, 1)

			dx = gl(i)%sl(1)%dx
			dt = gl(i)%sl(1)%dt
			nx = gl(i)%sl(1)%nx
			ny = gl(i)%sl(1)%ny

			SELECT CASE(study)
			CASE("coeffs")

				CALL POEM(i, phi_es, coef)
				es_ex(:) = ErrorNorms(phi_es, gl(i)%sl(1)%exSol, .FALSE.)
				app_es(:) = ErrorNorms(gl(i)%sl(1)%appSol, phi_es, .FALSE.)

			CASE("interp")

				CALL POEM_Interpolate(i, phi_es, coef, appSol)

				! Number of shared points and step sizes
				nsx = gl(i)%sl(3)%nsx; nsy = gl(i)%sl(3)%nsy
				sx = gl(i)%sl(3)%nx/nsx; sy = gl(i)%sl(3)%ny/nsy

				ALLOCATE(exSol(nsx,nsy), STAT=ef)
				IF (ef /= 0) THEN
					WRITE(*,*) "Error: Cannot allocate exSol !"
					STOP
				END IF

				! Select relevant points for calculation of errors
				DO k = 1, nsy
					kk = (k-1) * sy + 1
					DO j = 1, nsx
						jj = (j-1) * sx + 1
						exSol(j,k) = gl(i)%sl(3)%exSol(jj,kk)
					END DO
				END DO

				es_ex(:) = ErrorNorms(phi_es, exSol, .FALSE.)
				app_es(:) = ErrorNorms(appSol, phi_es, .FALSE.)

				DEALLOCATE(exSol, appSol, STAT=ef)
				IF (ef /= 0) THEN
					WRITE(*,*) "Error: Cannot deallocate exSol, appSol !"
					STOP
				END IF

			CASE DEFAULT
				WRITE(*,*) "Not going to perform Solution Verification ..."
				RETURN
			END SELECT

			SELECT CASE(refine)
			CASE ("t")
				es_ex_DE(1,i) = LOG10(dt)
			CASE ("c")
				es_ex_DE(1,i) = LOG10(dx)
			END SELECT
			es_ex_DE(2,i) = LOG10(es_ex(1))
			es_ex_DE(3,i) = LOG10(es_ex(2))
			es_ex_DE(4,i) = LOG10(es_ex(3))
			
			app_es_DE(1,i) = es_ex_DE(1,i)
			app_es_DE(2,i) = LOG10(app_es(1))
			app_es_DE(3,i) = LOG10(app_es(2))
			app_es_DE(4,i) = LOG10(app_es(3))
		
			cNorm(1,i) = es_ex_DE(1,i)
			DO j = 2, nc+1
				cNorm(j,i) = LOG10(NORM2(coef(j-1,:,:))/SQRT(REAL(nx*ny)))
			END DO

			WRITE(*,"(A,1X,3(A,1X,E13.6,1X))") &
				"es_ex:", "L1 =", es_ex(1), "L2 =", es_ex(2), "L8 =", es_ex(3)

			WRITE(*,"(A,1X,3(A,1X,E13.6,1X))") &
				"app_es:", "L1 =", app_es(1), "L2 =", app_es(2), "L8 =", app_es(3)

			WRITE(*,"(A)")

		END DO

		SELECT CASE(refine)
		CASE ("t")
			axes(1) = "log(dt)"
			cName = "C"
		CASE ("c")
			axes(1) = "log(dx)"
			cName = "D"
		END SELECT
		axes(2) = "log(error)"
		label3(1) = "L1"; label3(2) = "L2"; label3(3) = "L8"
		CALL PlotLine(1, "es_ex_DE.dat", "phi_es,exSol", axes, label3, es_ex_DE)
		CALL PlotLine(2, "app_es_DE.dat", "phi_1,phi_es", axes, label3, app_es_DE)

		WRITE(title, "(3(A,F4.2))") "rt=", rt, ",rx=", rx, ",ry=", ry
		axes(2) = "log(L2)"
		SELECT CASE (refine)
		CASE ("t")
			DO j = 1,nc
				WRITE(labelnc(j), "(3A)") cName, "dt", TRIM(sub(j)(1:1))
			END DO
		CASE ("c")
			DO j = 1,nc
				WRITE(labelnc(j), "(3A)") cName, "dx", TRIM(sub(j)(1:1))
			END DO
		END SELECT
		CALL PlotLine(3, "cNorm.dat", title, axes, labelnc, cNorm)
	
	END SUBROUTINE SolutionVerif

END MODULE Order_Verification_Study
