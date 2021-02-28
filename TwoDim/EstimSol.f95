MODULE Estimated_Exact_Solution

	USE Data_Structure
	USE Matrix_Inverse

CONTAINS

	SUBROUTINE POEM(igl, phi_es, coef)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: igl
		REAL, ALLOCATABLE, INTENT(OUT) :: phi_es(:,:), coef(:,:,:)

		INTEGER :: nx, ny, ef, r1, r2, jj1, jj2, kk1, kk2, i, j, k
		REAL, ALLOCATABLE :: eArr(:,:,:), matR(:,:), invR(:,:)
		REAL :: rp

		nx = gl(igl)%sl(1)%nx
		ny = gl(igl)%sl(1)%ny

		ALLOCATE(phi_es(nx,ny), coef(nc,nx,ny), eArr(nc,nx,ny), matR(nc,nc), invR(nc,nc), &
			STAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot allocate phi_es, coef, eArr, matR, invR !"
			STOP
		END IF

		DO i = 1, nc

			! Select spatially collocated grid points
			SELECT CASE(refine)
			CASE("t")
				r1 = 1.
				r2 = 1.
			CASE("c")
				r1 = 2**(i-1)
				r2 = 2**(i)
			CASE DEFAULT
				WRITE(*,*) "Error: Not written yet !"
				STOP
			END SELECT

			! Compute estimated error
			DO k = 1, ny
				kk1 = (k-1) * r1 + 1
				kk2 = (k-1) * r2 + 1
				DO j = 1, nx
					jj1 = (j-1) * r1 + 1
					jj2 = (j-1) * r2 + 1
					eArr(i,j,k) = gl(igl+i  )%sl(1)%appSol(jj2,kk2) &
						          - gl(igl+i-1)%sl(1)%appSol(jj1,kk1)
				END DO
			END DO

		END DO

		! Construct matrix of refinement ratios
		DO j = 1, nc
			jj1 = (j-1)*3
			rp = rt**(po(jj1+1)) * rx**(po(jj1+2)) * ry**(po(jj1+3))
			DO i = 1, nc
				matR(i,j) = rp**(i-1) * (rp - 1.)
			END DO
		END DO

		! Invert matrix
		invR(:,:) = MatrixInverse(matR)

		! Compute coefficient terms
		DO k = 1, ny
			coef(:,:,k) = MATMUL(invR, eArr(:,:,k))
		END DO

		! Compute estimated exact solution
		DO k = 1, ny
			DO j = 1, nx
				phi_es(j,k) = gl(igl)%sl(1)%appSol(j,k) ! note that 1st level is used
				DO i = 1, nc
					phi_es(j,k) = phi_es(j,k) - coef(i,j,k)
				END DO
			END DO
		END DO

		DEALLOCATE(eArr, matR, invR, STAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot deallocate eArr, matR, invR !"
			STOP
		END IF

	END SUBROUTINE POEM

	SUBROUTINE POEM_Interpolate(igl, phi_es, coef, phi_1, exSol)

		IMPLICIT NONE

		INTEGER, INTENT(IN) :: igl
		REAL, ALLOCATABLE, INTENT(OUT) :: phi_es(:,:), coef(:,:,:), phi_1(:,:), exSol(:,:)

		INTEGER :: nsx12, nsy12, nsx23, nsy23, sx1, sy1, sx2, sy2, ef, i, j, k, &
			ii1, ii2, jj1, jj2, kk1
		REAL, ALLOCATABLE :: e21(:,:), eArr(:,:,:), matR(:,:), invR(:,:)
		REAL :: rp
		TYPE(t_sub_level), POINTER :: l1, l2, l3

! =================================================================================== !
! Point to Grid Levels
! =================================================================================== !

		SELECT CASE(study)
		CASE ("interp")
			l1 => gl(igl)%sl(1)
			l2 => gl(igl)%sl(2)
			l3 => gl(igl)%sl(3)
		CASE ("coefin")
			l1 => gl(igl  )%sl(1)
			l2 => gl(igl+1)%sl(1)
			l3 => gl(igl+2)%sl(1)
		CASE DEFAULT
			WRITE(*,*) "Error: Should not reach here !"
			STOP
		END SELECT

! =================================================================================== !
! Define crucial constants
! =================================================================================== !

		! Number of shared points between the coarser and finer level
		nsx12 = l2%nsx; nsy12 = l2%nsy
		nsx23 = l3%nsx; nsy23 = l3%nsy

		! Step size of the coarser level (numerator of refinement ratio)
		sx1 = l1%nx/nsx12; sy1 = l1%ny/nsy12

		! Step size of the finer level (denominator of refinement ratio)
		sx2 = l2%nx/nsx12; sy2 = l2%ny/nsy12

! =================================================================================== !
! Allocate memory
! =================================================================================== !

		ALLOCATE(phi_es(nsx23,nsy23), coef(nc,nsx23,nsy23), phi_1(nsx23,nsy23), &
			exSol(nsx23,nsy23), e21(nsx12+1,nsy12+1), eArr(nc,nsx23,nsy23), matR(nc,nc), &
			invR(nc,nc), STAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot allocate phi_es, coef, phi_1, exSol, e21, eArr, &
				matR, invR !"
			STOP
		END IF

! =================================================================================== !
! Calculate approximate errors
! =================================================================================== !

		! e21
		e21(:,:) = 0
		DO j = 1, nsy12
			jj1 = (j-1) * sy1 + 1
			jj2 = (j-1) * sy2 + 1
			DO i = 1, nsx12
				ii1 = (i-1) * sx1 + 1
				ii2 = (i-1) * sx2 + 1
				e21(i,j) = l2%appSol(ii2,jj2) - l1%appSol(ii1,jj1)
			END DO
			e21(nsx12+1,j) = e21(1,j) ! convenient for interpolation
		END DO
		e21(:,nsy12+1) = e21(:,1) ! convenient for interpolation

		! e32
		eArr(:,:,:) = 0
		DO j = 1, nsy23
			jj1 = (j-1) * sy1 + 1
			jj2 = (j-1) * sy2 + 1
			DO i = 1, nsx23
				ii1 = (i-1) * sx1 + 1
				ii2 = (i-1) * sx2 + 1
				eArr(2,i,j) = l3%appSol(ii2,jj2) - l2%appSol(ii1,jj1)
			END DO
		END DO

! =================================================================================== !
! Interpolate approximate errors to shared points
! =================================================================================== !

		! Loop through irreducible units (IUs)
		DO j = 1, nsy23, sy2
			jj1 = (j-1) * sy1 / sy2 + 1 ! 1st point of IU in y-dir
			jj2 = jj1 + sy1             ! last point of IU in y-dir
			DO i = 1, nsx23, sx2
				ii1 = (i-1) * sx1 / sx2 + 1 ! 1st point of IU in x-dir
				ii2 = ii1 + sx1             ! last point of IU in x-dir
				eArr(1,i:i+sx1,j:j+sy1) = Interpolate(sx1,sy1,sx2,sy2,e21(ii1:ii2, jj1:jj2))
			END DO
		END DO

! =================================================================================== !
! Extract coefficient terms
! =================================================================================== !

		! Construct matrix of refinement ratios
		DO j = 1, nc
			jj1 = (j-1)*3
			rp = rt**(po(jj1+1)) * rx**(po(jj1+2)) * ry**(po(jj1+3))
			DO i = 1, nc
				matR(i,j) = rp**(i-1) * (rp - 1.)
			END DO
		END DO

		! Invert matrix
		invR(:,:) = MatrixInverse(matR)

		! Compute coefficient terms
		DO k = 1, nsy23
			coef(:,:,k) = MATMUL(invR, eArr(:,:,k))
		END DO

! =================================================================================== !
! Compute estimated exact solution
! =================================================================================== !

		phi_es(:,:) = 0
		DO k = 1, nsy23
			kk1 = (k-1) * sy2 + 1
			DO j = 1, nsx23
				jj1 = (j-1) * sx2 + 1
				phi_es(j,k) = l3%appSol(jj1,kk1) ! note that 3rd level is used
				DO i = 1, nc
					ii1 = (i-1) * 3
					rp = rt**(po(ii1+1)) * rx**(po(ii1+2)) * ry**(po(ii1+3))
					phi_es(j,k) = phi_es(j,k) - rp*rp*coef(i,j,k)
				END DO
			END DO
		END DO

! =================================================================================== !
! Construct phi_1 and exSol for solution verification
! =================================================================================== !

		phi_1(:,:) = phi_es(:,:) + eArr(1,:,:)

		exSol(:,:) = 0
		DO k = 1, nsy23
			kk1 = (k-1) * sy2 + 1
			DO j = 1, nsx23
				jj1 = (j-1) * sx2 + 1
				exSol(j,k) = l3%exSol(jj1,kk1) ! note that 3rd level is used
			END DO
		END DO

! =================================================================================== !
! Deallocate memory
! =================================================================================== !

		DEALLOCATE(e21, eArr, matR, invR, STAT=ef)
		IF (ef /= 0) THEN
			WRITE(*,*) "Error: Cannot deallocate e21, eArr, matR, invR !"
			STOP
		END IF

	END SUBROUTINE POEM_Interpolate

	FUNCTION Interpolate(sx1, sy1, sx2, sy2, e21)

		IMPLICIT NONE

		REAL :: Interpolate(0:sx1,0:sy1)
		INTEGER, INTENT(IN) :: sx1, sy1, sx2, sy2
		REAL, INTENT(IN) :: e21(0:sx1,0:sy1)

		INTEGER :: i, j, k, l
		REAL :: weight

		Interpolate(:,:) = 0

		!! j = 0
		Interpolate(0,0) = e21(0,0)
		DO i = 1, sx1
			! Two-point interpolation
			weight = REAL(i) / sx2
			Interpolate(i,0) = weight*e21(i-1,0) + (1.-weight)*e21(i,0)
		END DO

		!! j > 0
		DO j = 1, sy1

			! Two-point interpolation
			weight = REAL(j) / sy2
			Interpolate(0,j) = weight*e21(0,j-1) + (1.-weight)*e21(0,j)

			! Four-point interpolation
			DO i = 1, sx1
				DO l = j-1, j
					DO k = i-1, i
						weight = REAL(sx2 - ABS(sx1*i - sx2*k)) * REAL(sy2 - ABS(sy1*j - sy2*l))
						weight = weight	/ REAL(sx2*sy2)
						Interpolate(i,j) = Interpolate(i,j) + weight*e21(k,l)
					END DO
				END DO
			END DO

		END DO

	END FUNCTION Interpolate

END MODULE Estimated_Exact_Solution
